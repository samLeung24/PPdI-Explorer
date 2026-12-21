"""Build the small-molecule SDFs from local e-Drug3D and Drugs@FDA downloads."""

import argparse
import csv
import json
import math
import re
import subprocess
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from build_inventory import RAW, ROOT, registrations, table

FDA = RAW / "fda" / "drugsatfda_2026-12-18.zip"
OUTPUT = ROOT / "data" / "processed" / "drug_structures"
FILES = {"1": "fda_rx_otc.sdf", "2": "fda_rx_otc.sdf", "3": "fda_discontinued.sdf"}

# Full ingredient components only. An arbitrary substring can pick up a
# counterion, an ester or the payload of an antibody-drug conjugate.
FORMS = set("""
ACETATE ADIPATE ARGININE BENZOATE BESILATE BESYLATE BISULFATE BITARTRATE
BROMIDE CALCIUM CAMSYLATE CHLORIDE CHOLINE CITRATE DIFUMARATE DIHYDRATE
DIHYDROCHLORIDE DIMALEATE DIMEGLUMINE DIMESYLATE DIPHOSPHATE DIPOTASSIUM DISODIUM
DITOSYLATE ERBUMINE ESYLATE FUMARATE GLUCONATE GLUCURONATE HEMIFUMARATE
HIPPURATE HYDROBROMIDE HYDROCHLORIDE IODIDE ISETHIONATE L-MALATE LACTATE
LYSINE MALATE MALEATE MEGLUMINE MESYLATE MESYLATES METHYLBROMIDE METHYLSULFATE
MONOHYDRATE MONOSULFATE NAPSYLATE NITRATE OXALATE PAMOATE PHOSPHATE POLISTIREX
POTASSIUM PROCAINE S-MALATE SODIUM SUCCINATE SULFATE TARTRATE TOSYLATE
TRIFENATATE TROMETHAMINE XINAFOATE
""".split()) | {"SODIUM MONOHYDRATE", "NAPSYLATE ANHYDROUS", "CHLORIDE HYDROCHLORIDE",
                "SULFATE TOSYLATE"}

ALIASES = {
    "BETAMETHASONE PHOSPHATE": "BETAMETHASONE SODIUM PHOSPHATE",
    "CEFADROXIL": "CEFADROXIL/CEFADROXIL HEMIHYDRATE",
    "CEFTAROLINE": "CEFTAROLINE FOSAMIL",  # Check D1502 against CID 9852981 below.
    "DEXAMETHASONE PHOSPHATE": "DEXAMETHASONE SODIUM PHOSPHATE",
    "METHYLPREDNISOLONE SUCCINATE": "METHYLPREDNISOLONE SODIUM SUCCINATE",
    "MYCOPHENOLIC ACID": "MYCOPHENOLATE SODIUM",
    "RIBOFLAVIN PHOSPHATE": "RIBOFLAVIN 5'-PHOSPHATE",
    "TELOTRISTAT ETHYL": "TELOTRISTAT ETIPRATE",
}

# Release-specific review of short peptides and peptide drugs below 900 Da.
PEPTIDES = {
    "CAPREOMYCIN", "CARFILZOMIB", "DIFELIKEFALIN", "ELAMIPRETIDE", "EPTIFIBATIDE",
    "GLUTATHIONE DISULFIDE", "MACIMORELIN", "PENTAGASTRIN", "PROTIRELIN",
    "ROMIDEPSIN", "TROFINETIDE",
}


def ingredient_match(name, ingredient):
    if name == ingredient:
        return "exact"
    if ingredient == ALIASES.get(name):
        return "alias"
    if ingredient == "SODIUM " + name or (
        ingredient.startswith(name + " ") and ingredient[len(name) + 1:] in FORMS
    ):
        return "form"
    return ""


def fda_products(path):
    """Index non-biologic products by application and retain the exact product status."""
    with zipfile.ZipFile(path) as z:
        approved = {r["ApplNo"] for r in table(z, "Submissions")
                    if r["SubmissionType"] == "ORIG" and r["SubmissionStatus"] == "AP"}
        types = {r["ApplNo"]: r["ApplType"] for r in table(z, "Applications")
                 if r["ApplType"] in {"NDA", "ANDA"}}
        descriptions = {r["MarketingStatusID"]: r["MarketingStatusDescription"]
                        for r in table(z, "MarketingStatus_Lookup")}
        statuses = {(r["ApplNo"], r["ProductNo"]): r["MarketingStatusID"]
                    for r in table(z, "MarketingStatus")}
        products = defaultdict(list)
        for item in table(z, "Products"):
            app, product = item["ApplNo"], item["ProductNo"]
            code = statuses.get((app, product))
            if app not in approved or app not in types or code not in FILES:
                continue
            ingredients = item["ActiveIngredient"].strip().upper()
            if ingredients.startswith(("TRIPLE SULFA (", "TRISULFAPYRIMIDINES (")):
                ingredients = ingredients.split("(", 1)[1].removesuffix(")")
            for part in re.split(r";|, | \|\| | AND ", ingredients):
                products[app].append((part.strip(), code, types[app], product, descriptions[code]))
    return approved, products


def select_product(row, approved, products):
    links = set(re.findall(r"\bNDA (\d{6})\b", row[-1]))
    if not links:
        return "no application", {}
    if not links & approved:
        return "no original approval", {}
    candidates = []
    for app in links & approved:
        for ingredient, code, kind, product, status in products[app]:
            match = ingredient_match(row[1], ingredient)
            if match:
                candidates.append((code == "3", match != "exact", kind != "NDA",
                                   len(ingredient), app, product, ingredient, code, kind, status, match))
    if not candidates:
        return "no eligible ingredient match", {}
    _, _, _, _, app, product, ingredient, code, kind, status, match = min(candidates)
    return FILES[code], dict(application=f"{kind} {app}", product=f"Product {product}",
                             ingredient=ingredient, marketing_status=status, match=match)


def normalize(row, block):
    """Keep atom order, positions and bonds. Reconcile two source charge defects."""
    lines = block.splitlines()
    title = f"D{int(row[0]):04d} {row[1]}"
    lines[0] = title
    lines[1] = "  e-Drug3D          3D"
    lines[3] = lines[3][:30] + "999 V2000"
    n = int(lines[3][:3])
    xyz = [tuple(float(line[i:i+10]) for i in (0, 10, 20)) for line in lines[4:4+n]]
    if (len(set(xyz)) != n or not all(math.isfinite(x) for pt in xyz for x in pt)
            or len({pt[2] for pt in xyz}) < 2):
        raise ValueError(f"Invalid or flat coordinates in {title}")

    end = lines.index("M  END")
    repair = ""
    if row[0] == "271":
        # Tetravalent carbon 1 has a spurious +15 in both encodings (PubChem CID 6883).
        if lines[4][36:39] != "-11" or not lines[end-1].startswith("M  CHG  5   1  15"):
            raise ValueError("Recheck isosorbide dinitrate in this release")
        lines[4] = lines[4][:36] + "  0" + lines[4][39:]
        lines[end-1] = lines[end-1].replace("M  CHG  5   1  15", "M  CHG  4")
        repair = "neutral carbon 1"

    # M  CHG overrides atom charge codes. Some nitro/nitrate records list
    # negative oxygens but omit nitrogens explicitly marked +1 (code 3).
    listed = {int(i) for line in lines[:end] if line.startswith("M  CHG")
              for i in line.split()[3::2]}
    if listed:
        missing = [i for i, atom in enumerate(lines[4:4+n], 1)
                   if atom[31:34].strip() == "N" and int(atom[36:39]) == 3 and i not in listed]
        if missing:
            lines.insert(end, f"M  CHG{len(missing):3}" + "".join(f"{i:4}   1" for i in missing))
            repair = "restore N+ " + " ".join(map(str, missing))
    return "\n".join(line.rstrip() for line in lines).rstrip() + "\n\n", repair


def run(output, fda):
    rows, blocks = registrations()
    normalized = [normalize(row, b) for row, b in zip(rows, blocks, strict=True)]
    helper = Path(__file__).with_name("structure_properties.cjs")
    result = subprocess.run(["node", str(helper)], input=json.dumps([b for b, _ in normalized]),
                            stdout=subprocess.PIPE, text=True, check=True)
    properties = json.loads(result.stdout)
    approved, products = fda_products(fda)
    records = {name: [] for name in set(FILES.values())}
    index = []
    for row, (block, repair), props in zip(rows, normalized, properties, strict=True):
        key = f"D{int(row[0]):04d}"
        if key == "D0271" and props["inchikey"] != "MOYKHGMNXAOIAT-JGWLITMVSA-N":
            raise ValueError("D0271 differs from PubChem CID 6883")
        if key == "D1502" and not props["inchikey"].startswith("ZCCUWMICIWSJIX-NQJJCJBVSA-"):
            raise ValueError("D1502 differs from ceftaroline fosamil apart from protonation")
        selection, evidence = select_product(row, approved, products)
        if evidence and float(props["mw"]) >= 900:
            selection = "mass >= 900 Da"
        elif evidence and row[1] in PEPTIDES:
            selection = "peptide"
        number = ""
        if selection in records:
            tags = {"eDrug3D_ID": key, **props, **evidence, "charge_repair": repair}
            fields = "".join(f"> <{k}>\n{v}\n\n" for k, v in tags.items() if v)
            records[selection].append(block + fields + "$$$$\n")
            number = len(records[selection])
        index.append(dict(eDrug3D_ID=key, name=row[1], CAS=row[2], selection=selection,
                          record=number, **props, charge_repair=repair, **evidence))

    output.mkdir(parents=True, exist_ok=True)
    for filename, items in records.items():
        (output / filename).write_bytes("".join(items).encode("ascii"))
    with (output / "index.csv").open("w", encoding="utf-8", newline="") as stream:
        fields = ["eDrug3D_ID", "name", "CAS", "selection", "record", "inchikey", "mw",
                  "charge_repair", "application", "product", "ingredient", "marketing_status", "match"]
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(index)
    print(dict(Counter(item["selection"] for item in index)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--fda", type=Path, default=FDA)
    args = parser.parse_args()
    run(args.output_dir, args.fda)
