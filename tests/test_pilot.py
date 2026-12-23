"""Regression checks for the deposited pilot. Run with python -m unittest discover -s tests."""

import csv
import hashlib
import math
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMPOUNDS = "data/processed/compounds"
DRUG_STRUCTURES = "data/processed/drug_structures"
SCREENING = "data/processed/screening_library"
SCREENING_RESULTS = "results/screening"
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

    def test_generated_files(self):
        """Check each manifest against its own directory, even without rebuild inputs."""
        for directory in ("data/processed", "results"):
            for name, expected in manifest(f"{directory}/checksums.txt").items():
                with self.subTest(name=name):
                    self.assertTrue(name.startswith(f"{directory}/"))
                    path = ROOT / name
                    if not path.exists() and name.startswith(f"{COMPOUNDS}/"):
                        continue  # The pilot exports are local to each checkout.
                    self.assertEqual(digest(path), expected)

    def rebuild(self, script, *directories):
        expected = {}
        for directory in directories:
            checks = manifest(Path(directory).parent / "checksums.txt")
            files = {Path(p).name: sha for p, sha in checks.items() if p.startswith(f"{directory}/")}
            self.assertTrue(files)
            self.assertTrue(expected.keys().isdisjoint(files))
            expected.update(files)
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(
                [sys.executable, "-B", str(ROOT / "scripts" / script), "--output-dir", tmp],
                cwd=tmp, check=True,
            )
            self.assertEqual({p.name: digest(p) for p in Path(tmp).iterdir()}, expected)

    def test_contacts_rebuild(self):
        self.rebuild("check_sites.py", "results/contacts")

    @unittest.skipUnless(all((ROOT / p).is_file() for p in DRUG_INPUTS),
                         "Install the local drug inputs listed in data/README.md")
    def test_inventory_rebuild(self):
        self.rebuild("build_inventory.py", COMPOUNDS)

    def test_screening_library(self):
        """Verify the distributed screen and its metabolite subset without local snapshots."""
        folder = ROOT / SCREENING
        rows = read_csv(folder / "screening_library.csv")
        self.assertEqual(len(rows), 1614)
        self.assertEqual(len({r["name"] for r in rows}), 1413)
        self.assertEqual(len({r["CAS"] for r in rows}), 1443)
        self.assertEqual(len({r["inchikey"] for r in rows}), len(rows))
        self.assertEqual(len({r["eDrug3D_ID"] for r in rows}), len(rows))
        matched = {r["eDrug3D_ID"] for r in read_csv(ROOT / DRUG_STRUCTURES / "index.csv")
                   if r["selection"] == "fda_rx_otc.sdf"}
        audit = read_csv(folder / "unlinked_metabolites.csv")
        self.assertEqual(len(audit), 205)
        added = {r["eDrug3D_ID"] for r in audit if r["reason"] == "Included"}
        self.assertEqual(len(added), 203)
        self.assertTrue(matched.isdisjoint(added))
        self.assertEqual({r["eDrug3D_ID"] for r in rows}, matched | added)

        blocks = (folder / "screening_library.sdf").read_bytes().split(b"$$$$\n")
        self.assertEqual(blocks.pop(), b"")
        subset = []
        for row, block in zip(rows, blocks, strict=True):
            self.assertEqual(block.split(maxsplit=1)[0].decode("ascii"), row["eDrug3D_ID"])
            self.assertIn(f'> <screening_group>\n{row["group"]}\n'.encode(), block)
            if row["eDrug3D_ID"] in added:
                self.assertFalse(row["application"])
                self.assertTrue(row["parent_IDs"])
                self.assertLess(float(row["mw_Da"]), 900)
                subset.append(block + b"$$$$\n")
        self.assertEqual(b"".join(subset), (folder / "active_metabolites.sdf").read_bytes())

    def test_screening_library_rebuild(self):
        inputs = manifest(f"{SCREENING}/input_hashes.txt")
        if not all((ROOT / name).is_file() for name in inputs):
            self.skipTest("Install the local e-Drug3D inputs and build the initial inventory")
        for name, sha in inputs.items():
            self.assertEqual(digest(ROOT / name), sha, name)
        self.rebuild("build_screening_library.py", SCREENING, SCREENING_RESULTS)

    def test_drug_structure_files(self):
        """Check the distributed bundles even in a checkout without the raw snapshots."""
        folder = ROOT / DRUG_STRUCTURES
        files = {"fda_rx_otc.sdf": (1411, {"Prescription", "Over-the-counter"}),
                 "fda_discontinued.sdf": (419, {"Discontinued"})}
        index = read_csv(folder / "index.csv")
        self.assertEqual(len(index), 2197)
        self.assertEqual(len({r["eDrug3D_ID"] for r in index}), 2197)
        self.assertEqual(len({r["inchikey"] for r in index}), 2197)
        for row in index:
            self.assertEqual(bool(row["record"]), row["selection"] in files)
        for name, (count, statuses) in files.items():
            entries = [r for r in index if r["selection"] == name]
            blocks = (folder / name).read_text(encoding="ascii").split("$$$$\n")
            self.assertEqual(blocks.pop(), "")
            self.assertEqual(len(blocks), count)
            for i, (row, block) in enumerate(zip(entries, blocks, strict=True), 1):
                self.assertEqual(int(row["record"]), i)
                self.assertIn(row["marketing_status"], statuses)
                self.assertRegex(row["application"], r"^A?NDA \d{6}$")
                self.assertRegex(row["product"], r"^Product \d{3}$")
                self.assertIn(row["match"], {"exact", "form", "alias"})
                self.assertLess(float(row["mw"]), 900)
                tags = dict(re.findall(r"^> <([^>]+)>\n([^\n]+)", block, re.M))
                for field in ("eDrug3D_ID", "name", "inchikey", "application", "product",
                              "marketing_status", "ingredient", "match", "mw", "charge_repair"):
                    self.assertEqual(tags.get(field, ""), row[field])
                lines = block.splitlines()
                self.assertEqual(lines[1][20:22], "3D")
                n = int(lines[3][:3])
                xyz = [tuple(map(float, line.split()[:3])) for line in lines[4:4+n]]
                self.assertEqual(len(set(xyz)), n)
                self.assertTrue(all(math.isfinite(x) for point in xyz for x in point))
                self.assertGreater(len({point[2] for point in xyz}), 1)

    @unittest.skipUnless(all((ROOT / p).is_file() for p in DRUG_INPUTS[:2]) and
                         (ROOT / "data/raw/fda/drugsatfda_2026-12-18.zip").is_file(),
                         "Install the local inputs for the 3D library rebuild")
    def test_drug_structure_rebuild(self):
        if not shutil.which("node") or subprocess.run(
            ["node", "-e", "require.resolve('@rdkit/rdkit')"], cwd=ROOT / "scripts",
            stderr=subprocess.DEVNULL,
        ).returncode:
            self.skipTest("Install Node.js and @rdkit/rdkit to regenerate the 3D library")
        self.rebuild("build_drug_structures.py", DRUG_STRUCTURES)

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
