"""Create common protein-only A/B inputs to P2Rank and FTMap from assembly 1."""

import argparse
import csv
import gzip
import hashlib
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data" / "raw" / "pdb"
INPUTS = ROOT / "data" / "processed" / "pockets"
RESULTS = ROOT / "results" / "pockets"
P2RANK = RESULTS / "p2rank"
PDB_IDS = ("2BZ1", "1T4B", "2BZ0", "1T4D", "1GL3")


def atoms(pid):
    model = 1
    with gzip.open(SOURCE / (pid + ".pdb1.gz"), "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith("MODEL "):
                model = int(line.split()[1])
            if not line.startswith(("ATOM  ", "HETATM")) or line[16] not in " A":
                continue
            assert line[26] == " " and int(line[22:26]) > 0
            chain = {1: "A", 2: "B"}[model] if pid == "2BZ1" else line[21]
            if line[76:78].strip() not in ("H", "D") and float(line[54:60]) > 0:
                yield (line[:21] + chain + line[22:]).rstrip()


def make(pid, output_dir):
    rows = []
    n = 0
    counts = Counter()
    mses = set()
    data = list(atoms(pid))
    for ch in "AB":
        for line in data:
            if line[21] != ch:
                continue
            if line[17:20] == "MSE":
                mses.add(line[21:26])
                line = "ATOM  " + line[6:17] + "MET" + line[20:]
                if line[12:16].strip() == "SE":
                    line = line[:12] + " SD " + line[16:76] + " S"
            if not line.startswith("ATOM  "):
                continue
            if pid.startswith("2") and int(line[22:26]) == 174:
                assert line[12:16].strip() == "N"
                continue
            assert line[76:78].strip() in {"C", "N", "O", "S"} and not line[16].strip()
            if line[12:16].strip() == "CA":
                counts[ch] += 1
            n += 1
            last = line[17:27]
            rows.append("ATOM  " + f"{n:5d}" + line[11:])
        n += 1
        rows.append(f"TER   {n:5d}      " + last)
    assert (counts["A"], counts["B"]) == {"2BZ1": (173, 173), "2BZ0": (168, 173)}.get(
        pid, (367, 367)
    )
    rows.append("END")
    out = output_dir / (pid + ".pdb")
    out.write_text("\n".join(rows) + "\n", encoding="ascii", newline="\n")

    def sha(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    return (
        pid,
        1,
        counts["A"],
        counts["B"],
        n - 2,
        len(mses),
        sha(SOURCE / (pid + ".pdb1.gz")),
        sha(out),
    )


def prepare(output_dir):
    output_dir.mkdir(exist_ok=True, parents=True)
    with (output_dir / "manifest.csv").open("w", newline="", encoding="ascii") as f:
        w = csv.writer(f)
        w.writerow(
            "PDB assembly A_res B_res heavy_atoms MSE_to_MET source_SHA256 input_SHA256".split()
        )
        for pid in PDB_IDS:
            w.writerow(make(pid, output_dir))
    # P2Rank resolves each path relative to the dataset file.
    (output_dir / "five.ds").write_text(
        "".join(pid + ".pdb\n" for pid in PDB_IDS), encoding="ascii", newline="\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=INPUTS)
    prepare(parser.parse_args().output_dir)
