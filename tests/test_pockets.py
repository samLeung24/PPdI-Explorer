"""Offline regression checks for the Step 1 repository layout."""

import csv
import hashlib
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "data/processed/pockets"
RESULTS = ROOT / "results/pockets"
IDS = {"2BZ1", "2BZ0", "1T4B", "1T4D", "1GL3"}


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, skipinitialspace=True))


def run_script(name, directory, *args):
    subprocess.run(
        [sys.executable, "-B", str(ROOT / "scripts" / name), *args],
        cwd=directory,
        check=True,
    )


class PocketTests(unittest.TestCase):
    def test_prepare_from_repository_assemblies(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_script("prepare_pockets.py", tmp, "--output-dir", tmp)
            rebuilt = Path(tmp)
            names = {f"{pid}.pdb" for pid in IDS}
            self.assertEqual(set((rebuilt / "five.ds").read_text().splitlines()), names)
            for name in names | {"manifest.csv", "five.ds"}:
                self.assertEqual((rebuilt / name).read_bytes(), (INPUTS / name).read_bytes())

    def test_prediction_and_viewer_inputs(self):
        rows = records(RESULTS / "pockets.csv")
        self.assertEqual(len(rows), 55)
        self.assertEqual(sum(r["two_chains"] == "yes" for r in rows), 31)
        self.assertEqual({r["PDB"] for r in records(RESULTS / "ftmap-status.csv")}, IDS)
        for row in records(INPUTS / "manifest.csv"):
            pid = row["PDB"]
            with self.subTest(pdb=pid):
                p2 = RESULTS / "p2rank"
                vis = p2 / "visualizations/data"
                model = (vis / f"{pid}.pdb").read_bytes()
                self.assertEqual(hashlib.sha256(model).hexdigest(), row["input_SHA256"])
                self.assertTrue((vis / f"{pid}.pdb_points.pdb.gz").is_file())
                saved = [(r["rank"], r["probability"]) for r in rows if r["pdb"] == pid]
                raw = records(p2 / f"{pid}.pdb_predictions.csv")
                self.assertEqual(saved, [(r["rank"], r["probability"]) for r in raw])

    def test_offline_viewer_rebuild(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "viewer.html"
            run_script("render_pockets.py", tmp, "--output", str(report))
            saved = ROOT / "reports/interface-pockets.html"
            self.assertEqual(report.read_bytes(), saved.read_bytes())
            for path in ("../results/pockets/pockets.csv", "../docs/step-1-pockets.md"):
                self.assertIn(f'href="{path}"', saved.read_text(encoding="utf-8"))
                self.assertTrue((saved.parent / path).is_file())
