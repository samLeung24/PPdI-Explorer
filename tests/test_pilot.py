"""Regression checks for the deposited pilot. Run with python -m unittest discover -s tests."""

import csv
import hashlib
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DRUG_INPUTS = (
    "data/raw/edrug3d/e-Drug3D_2197.sdf",
    "data/raw/edrug3d/e-Drug3D_2197_RD.txt",
    "data/raw/fda/drugsatfda.zip",
)


def manifest(path):
    rows = (ROOT / path).read_text(encoding="utf-8").splitlines()
    return {name: sha for sha, name in (line.split("  ", 1) for line in rows)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


class PilotTests(unittest.TestCase):
    def test_inputs(self):
        for name, expected in manifest("data/source_checksums.txt").items():
            with self.subTest(name=name):
                path = ROOT / name
                if not path.is_file() and name.startswith(("data/raw/edrug3d/", "data/raw/fda/")):
                    continue  # Local drug snapshots are optional for structural analysis.
                self.assertEqual(digest(path), expected)

    def rebuild(self, script, section):
        checks = manifest("results/checksums.txt")
        relevant = [p for p in checks if p.startswith(f"results/{section}/")]
        self.assertTrue(relevant)
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(
                [sys.executable, "-B", str(ROOT / "scripts" / script), "--output-dir", tmp],
                cwd=tmp, check=True,
            )
            for name in relevant:
                with self.subTest(name=name):
                    self.assertEqual(digest(Path(tmp) / Path(name).name), checks[name])
                    if section == "contacts" or (ROOT / name).exists():
                        self.assertEqual(digest(ROOT / name), checks[name])

    def test_contacts_rebuild(self):
        self.rebuild("check_sites.py", "contacts")

    @unittest.skipUnless(all((ROOT / p).is_file() for p in DRUG_INPUTS),
                         "Install the local drug inputs listed in data/README.md")
    def test_inventory_rebuild(self):
        self.rebuild("build_inventory.py", "compounds")

    def test_contact_counts(self):
        sites = read_csv(ROOT / "results/contacts/site_contacts.csv")
        chains = read_csv(ROOT / "results/contacts/site_by_chain.csv")
        self.assertEqual((len(sites), len(chains)), (63, 262))
        for cutoff, expected in [(4, 54), (5, 60), (6, 61)]:
            column = f"primary_within_{cutoff}A"
            self.assertEqual(sum(int(r[column] or 0) > 0 for r in sites), expected)
        for site in sites:
            for role in ("primary", "comparison"):
                copies = [
                    c for c in chains if c["pdb"] == site[f"{role}_pdb"]
                    and c["site"] == site["uniprot_site"]
                ]
                values = [c["homomer_A"] for c in copies if c["homomer_A"]]
                self.assertEqual(len(copies), int(site[f"{role}_total_copies"]))
                self.assertEqual(len(values), int(site[f"{role}_observed_copies"]))
                self.assertEqual(min(values, key=float, default=""), site[f"{role}_closest_A"])
                count = sum(r["contact_5A"] == "yes" for r in copies)
                self.assertEqual(str(count) if values else "", site[f"{role}_within_5A"])

    def test_mapping_and_missing_coordinates(self):
        sites = read_csv(ROOT / "results/contacts/site_contacts.csv")
        by_key = {(r["gene"], r["uniprot_site"]): r for r in sites}
        self.assertEqual(by_key["aceE", "180H"]["primary_pdb_position"], "179")
        self.assertEqual(by_key["aceE", "404K"]["comparison_within_5A"], "")
        self.assertEqual(by_key["acpS", "58E"]["primary_within_5A"], "0")
        self.assertEqual(by_key["acpS", "5G"]["primary_total_copies"], "3")
        self.assertEqual(by_key["ribA", "31D"]["comparison_total_copies"], "2")
