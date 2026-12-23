"""Build the PPdI screening library and compare it with the initial FDA matches."""

import argparse
import csv
import hashlib
from pathlib import Path

from build_drug_structures import PEPTIDES, normalize
from build_inventory import ROOT, field, registrations

OUTPUT = ROOT / "data" / "processed" / "screening_library"
RESULTS = ROOT / "results" / "screening"
INVENTORY = "data/processed/compounds/drug_inventory.csv"
INDEX = "data/processed/drug_structures/index.csv"
FDA_SDF = "data/processed/drug_structures/fda_rx_otc.sdf"
PK = "data/raw/edrug3d/e-Drug3D_2197_PK.txt"
INPUTS = (
    INVENTORY, INDEX, FDA_SDF, PK,
    "data/raw/edrug3d/e-Drug3D_2197_RD.txt",
    "data/raw/edrug3d/e-Drug3D_2197.sdf",
    "scripts/build_inventory.py",
    "scripts/build_drug_structures.py",
)


def read_csv(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    keyed = {r["eDrug3D_ID"]: r for r in rows}
    if len(rows) != len(keyed):
        raise ValueError(f"Duplicate structure ID in {path}")
    return keyed


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def key(value):
    return f"D{int(value):04d}"


def read_parents(index):
    lines = (ROOT / PK).read_text(encoding="latin-1").splitlines()
    head = [v.strip().lstrip("#") for v in lines[0].split(";")]
    pk = {}
    for line in lines[1:]:
        row = dict(zip(head, [v.strip() for v in line.split(";")], strict=True))
        k = key(row["ID"])
        if k in pk:
            raise ValueError(f"Duplicate pharmacokinetics record for {k}")
        pk[k] = row
    if index.keys() != pk.keys():
        raise ValueError("The pharmacokinetics table and structure index cover different IDs")
    parents = {}
    for k, r in index.items():
        if (r["name"], r["CAS"]) != (pk[k]["Name"], pk[k]["CAS"]):
            raise ValueError(f"Pharmacokinetics identity mismatch for {k}")
        parents[k] = [key(x) for x in pk[k]["Is_a_Metabolite"].split()]
        if not all(x in index for x in parents[k]):
            raise ValueError(f"Unknown parent for {k}")
    return parents, {k: row["Status"] for k, row in pk.items()}


def library_counts(index, parents, initial, matched, unlinked, added):
    # Names and CAS numbers can repeat across structures. Intersect each field separately.
    filtered = matched | added
    columns = ("name", "CAS", "eDrug3D_ID")

    def values(ids, col):
        return {index[k][col] for k in ids}

    def counts(title, sets):
        return dict(zip(("group", "unique_names", "unique_CAS", "structures"),
                        [title] + [len(s) for s in sets]))

    def totals(title, ids):
        return counts(title, [values(ids, c) for c in columns])

    pairs = [(values(initial, c), values(filtered, c)) for c in columns]
    return [
        totals("Initial FDA-matched library", initial),
        totals("Filtered small-molecule library", filtered),
        counts("Initial only", [a - b for a, b in pairs]),
        counts("Both libraries", [a & b for a, b in pairs]),
        counts("Filtered only", [b - a for a, b in pairs]),
        totals("Filtered FDA-matched products", matched),
        totals("Unlinked active metabolites before filters", unlinked),
        totals("Active metabolites added", added),
        totals("Metabolites already in filtered FDA matches", {k for k in matched if parents[k]}),
        totals("Source", index),
    ]


def run(out, results):
    inventory = read_csv(INVENTORY)
    index = read_csv(INDEX)
    if inventory.keys() != index.keys():
        raise ValueError("The inventory and structure index cover different IDs")
    for k, r in index.items():
        if (r["name"], r["CAS"]) != (inventory[k]["name"], inventory[k]["CAS"]):
            raise ValueError(f"Inventory identity mismatch for {k}")
    parents, statuses = read_parents(index)

    initial = {k for k, r in inventory.items() if r["group"].startswith("1.")}
    matched = {k for k, r in index.items() if r["selection"] == "fda_rx_otc.sdf"}
    unlinked = {k for k, r in index.items() if r["selection"] == "no application" and
                inventory[k]["n_applications"] == "0" and parents[k]}
    added = {k for k in unlinked if float(index[k]["mw"]) < 900 and index[k]["name"] not in PEPTIDES}
    filtered = matched | added
    if matched & added or initial & added or any(index[k]["application"] for k in added):
        raise ValueError("A metabolite without an application also has an FDA match")
    keys = {index[k]["inchikey"] for k in filtered}
    if "" in keys or len(keys) != len(filtered):
        raise ValueError("Missing or duplicate screening InChIKey")

    # Keep the source drug name, CAS and parent IDs separate. The same name may
    # identify more than one molecule, especially in source metabolite families.
    rows, blocks = registrations()
    raw = {key(row[0]): (row, block) for row, block in zip(rows, blocks, strict=True)}
    fda_records = (ROOT / FDA_SDF).read_text(encoding="ascii").split("$$$$\n")
    if fda_records.pop() != "":
        raise ValueError("Unterminated FDA structure record")
    fda = {field(b, "eDrug3D_ID"): b for b in fda_records}
    if set(fda) != matched or len(fda) != len(fda_records):
        raise ValueError("FDA structures and index disagree")

    def source(k):
        if k in matched:
            return "FDA-matched ingredient"
        if k in added:
            return "Active metabolite without application link"
        return "Excluded"

    def describe(k):
        r = index[k]
        return dict(eDrug3D_ID=k, name=r["name"], CAS=r["CAS"], inchikey=r["inchikey"],
                    mw_Da=r["mw"], group=source(k), in_initial=k in initial,
                    in_filtered=k in filtered, source_metabolite=bool(parents[k]),
                    parent_IDs=" ".join(parents[k]), parent_names=" | ".join(index[p]["name"] for p in parents[k]),
                    source_status=statuses[k], application=r["application"],
                    ingredient=r["ingredient"], marketing_status=r["marketing_status"],
                    ingredient_match=r["match"], source_selection=r["selection"])

    out.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)
    ordered = list(fda) + sorted(added)
    # Validate all records before replacing either SDF.
    records = []
    supplement = []
    for k in ordered:
        r = index[k]
        if k in added:
            block, repair = normalize(*raw[k])
            if repair != r["charge_repair"]:
                raise ValueError(f"Charge repair mismatch for {k}")
            tags = {name: r[name] for name in ("eDrug3D_ID", "inchikey", "mw", "charge_repair")}
        else:
            block, tags = fda[k], {}
        tags["screening_group"] = source(k)
        if parents[k]:
            tags["parent_eDrug3D_IDs"] = " ".join(parents[k])
        block += "".join(f"> <{t}>\n{v}\n\n" for t, v in tags.items() if v)
        for tag in ("eDrug3D_ID", "inchikey", "cas", "name"):
            if field(block, tag) != r["CAS" if tag == "cas" else tag]:
                raise ValueError(f"Incorrect {tag} in structure {k}")
        records.append(block + "$$$$\n")
        if k in added:
            supplement.append(records[-1])

    (out / "screening_library.sdf").write_bytes("".join(records).encode("ascii"))
    (out / "active_metabolites.sdf").write_bytes("".join(supplement).encode("ascii"))

    write_csv(out / "screening_library.csv", [describe(k) for k in ordered])
    write_csv(out / "unlinked_metabolites.csv", [
        dict(describe(k), reason="Included" if k in added else
             ("Mass >= 900 Da" if float(index[k]["mw"]) >= 900 else "Peptide")) for k in sorted(unlinked)
    ])
    hashes = "".join(f"{hashlib.sha256((ROOT / p).read_bytes()).hexdigest()}  {p}\n" for p in INPUTS)
    (out / "input_hashes.txt").write_text(hashes, encoding="utf-8", newline="\n")
    summary = library_counts(index, parents, initial, matched, unlinked, added)
    write_csv(results / "library_counts.csv", summary)
    print(f"{len(matched)} FDA matches + {len(added)} active metabolites = {len(filtered)} structures")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="Write all six files together outside the default folders")
    args = parser.parse_args()
    run(args.output_dir or OUTPUT, args.output_dir or RESULTS)
