"""Join the e-Drug3D 2197 release to the local Drugs@FDA snapshot using the standard library."""

import argparse
import csv
import io
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RELEASE = RAW / "edrug3d"
DEFAULT_OUT = ROOT / "data" / "processed" / "compounds"


def table(archive, name):
    with archive.open(f"{name}.txt") as stream:
        with io.TextIOWrapper(stream, encoding="latin1", newline="") as text:
            yield from csv.DictReader(text, delimiter="\t", quoting=csv.QUOTE_NONE)


def fda_index():
    """Keep application-level approvals separate from product-level marketing status."""
    with zipfile.ZipFile(RAW / "fda" / "drugsatfda.zip") as archive:
        approved = {
            r["ApplNo"] for r in table(archive, "Submissions")
            if r["SubmissionType"] == "ORIG" and r["SubmissionStatus"] == "AP"
        }
        live = {
            (r["ApplNo"], r["ProductNo"]) for r in table(archive, "MarketingStatus")
            if r["MarketingStatusID"] in {"1", "2"}
        }
        products = defaultdict(list)
        for row in table(archive, "Products"):
            app, product = row["ApplNo"], row["ProductNo"]
            if app in approved and row.get("ActiveIngredient"):
                ingredient = row["ActiveIngredient"].strip().upper()
                products[app].append(((app, product) in live, product, ingredient))
        types = {r["ApplNo"]: r["ApplType"] for r in table(archive, "Applications")}
    return approved, approved & {app for app, _ in live}, products, types


def complexity(block):
    """Count non-H atoms and carbonyl carbons attached to N using supplied bonds."""
    lines = block.splitlines()
    na, nb = int(lines[3][:3]), int(lines[3][3:6])
    elements = {i + 1: line.split()[3] for i, line in enumerate(lines[4:4 + na])}
    neighbors = defaultdict(set)
    for bond in lines[4 + na:4 + na + nb]:
        a, b, order = (int(bond[i:i + 3]) for i in (0, 3, 6))
        neighbors[a].add((elements[b], order))
        neighbors[b].add((elements[a], order))
    if len(neighbors) != na:
        raise ValueError("Unexpected disconnected atom in this SDF release")
    heavy = sum(e != "H" for e in elements.values())
    carbonyls = sum(
        e == "C" and {("O", 2), ("N", 1)} <= neighbors[i] for i, e in elements.items()
    )
    return heavy, carbonyls


def field(block, name):
    match = re.search(r"^>\s*<" + name + r">\n([^\n]*)", block, flags=re.M)
    if not match:
        raise ValueError(f"Missing SDF field {name}")
    return match[1].strip()


def registrations():
    text = (RELEASE / "e-Drug3D_2197_RD.txt").read_text(encoding="latin1")
    rows = [[v.strip() for v in line.split(" ; ")] for line in text.splitlines()[1:]]
    sdf = (RELEASE / "e-Drug3D_2197.sdf").read_text(encoding="latin1")
    blocks = sdf.split("$$$$\n")
    if blocks.pop() != "" or len(blocks) != len(rows) or len(rows) != 2197:
        raise ValueError("Expected 2,197 complete records in each e-Drug3D input")
    if len({r[0] for r in rows}) != len(rows):
        raise ValueError("Duplicate e-Drug3D ID")
    for row, block in zip(rows, blocks, strict=True):
        if len(row) != 8 or "M  END" not in block:
            raise ValueError(f"Malformed record {row[0]}")
        if [field(block, k) for k in ("ID", "name", "cas")] != row[:3]:
            raise ValueError(f"Registration and SDF mismatch for {row[0]}")
    return rows, blocks


def classify(row, block, copies, index):
    approved, active, products, types = index
    i, name, cas, year, status, _, _, source_links = row
    heavy, carbonyls = complexity(block)
    linked = set(re.findall(r"NDA (\d+)", source_links))
    confirmed = linked & approved
    current = linked & active
    pattern = re.compile(r"(?<![A-Z0-9])" + re.escape(name) + r"(?![A-Z0-9])")
    examples = [
        (on, bool(pattern.search(ing)), app, p, ing)
        for app in sorted(confirmed) for on, p, ing in products[app]
    ]
    if any(on and ok for on, ok, *_ in examples):
        group = "1. Rx or OTC with ingredient text match"
    elif current:
        group = "2. Rx or OTC link only - check ingredient"
    elif confirmed:
        group = "3. Approved application without linked Rx or OTC"
    elif linked:
        group = "4. Application listed - original approval unconfirmed"
    else:
        group = "5. No application listed"

    # Pick a deterministic example. The CSV provides counts across all linked applications.
    if examples:
        _, _, app, p, ing = min(examples, key=lambda x: (-x[0], -x[1], len(x[4]), x[2], x[3]))
    else:
        app = min(current or confirmed or linked or {""})
        p = ing = ""
    base = "https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo="
    return dict(
        eDrug3D_ID="D" + i.zfill(4), name=name, CAS=cas, group=group,
        heavy_atoms=heavy, carbonyls_attached_to_N=carbonyls, structure_rows_for_name=copies,
        eDrug3D_first_year=year if year != "0" else "", eDrug3D_status=status,
        n_applications=len(linked), n_original_approvals=len(confirmed),
        n_approvals_with_Rx_or_OTC=len(current),
        example_application=f"{types.get(app, 'Application')} {app}" if app else "",
        example_product=f"Product {p}" if p else "", example_ingredient=ing,
        example_link=base + app if app else "", sdf_ID=i,
    )


def run(output_dir):
    rows, blocks = registrations()
    index = fda_index()
    counts = Counter(row[1] for row in rows)
    inventory, subset, matched = [], [], []
    for row, block in zip(rows, blocks, strict=True):
        record = classify(row, block, counts[row[1]], index)
        inventory.append(record)
        # Replace only the title. The chemistry is unchanged.
        title = f"{record['eDrug3D_ID']} {record['name']}"
        item = (title + "\n" + block.split("\n", 1)[1] + "$$$$\n").encode("latin1")
        if record["n_original_approvals"]:
            subset.append(item)
        if record["group"].startswith("1."):
            matched.append(item)
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "application_linked.sdf").write_bytes(b"".join(subset))
    (output_dir / "ingredient_matched.sdf").write_bytes(b"".join(matched))
    inventory.sort(key=lambda x: (x["group"], x["name"], x["eDrug3D_ID"]))
    with (output_dir / "drug_inventory.csv").open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(inventory[0]))
        writer.writeheader()
        writer.writerows(inventory)
    print(f"{len(inventory)} structures, {len(subset)} application links, {len(matched)} matches")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    run(parser.parse_args().output_dir)
