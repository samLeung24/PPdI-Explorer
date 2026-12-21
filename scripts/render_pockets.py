"""Build a local, self-contained viewer of the measured P2Rank geometry."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from compare_pockets import data, fit, getca, ligmodel, read_pockets, tgt, xyz
from prepare_pockets import PDB_IDS, RESULTS, ROOT, atoms

REPORT = ROOT / "reports" / "interface-pockets.html"


def loadfile(name):
    with (RESULTS / name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def render(output):
    records = loadfile("pockets.csv")
    ft = {r["PDB"]: r for r in loadfile("ftmap-status.csv")}
    hot = loadfile("ftmap-sites.csv") if (RESULTS / "ftmap-sites.csv").exists() else []
    db = {}
    for pid in PDB_IDS:
        lines = data(pid)
        src = ligmodel(pid)
        rr, tt, _, _ = fit(getca(src), getca(pid))
        lig = [
            list(np.round(np.array(xyz(line)) @ rr + tt, 3))
            for line in atoms(src)
            if line[17:20] in ("G2P", "NDP")
        ]
        pts = [
            dict(chain=line[21], n=int(line[22:26]), pos=xyz(line))
            for line in lines
            if line[12:16].strip() == "CA"
        ]
        ps = [r for r in records if r["pdb"] == pid]
        for p, q in zip(ps, read_pockets(pid), strict=True):
            serials = set(map(int, q["surf_atom_ids"].split()))
            p["wall"] = [[line[21], *xyz(line)] for line in lines if int(line[6:11]) in serials]
        db[pid] = dict(
            protein=tgt(pid),
            ca=pts,
            ref=src,
            lig=lig,
            pockets=ps,
            ft=ft[pid],
            hot=[s for s in hot if s["pdb"] == pid],
        )
    template = Path(__file__).with_name("pocket_report.html").read_text(encoding="utf-8")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        template.replace("/*DATA*/", json.dumps(db, separators=(",", ":")).replace("</", "<\\/")),
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=REPORT)
    render(parser.parse_args().output)
