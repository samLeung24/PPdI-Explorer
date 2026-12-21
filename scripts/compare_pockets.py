"""Compare pockets in a shared dimer frame and check static solvent access."""

import argparse
import csv
from pathlib import Path

import numpy as np
from prepare_pockets import INPUTS, P2RANK, PDB_IDS, RESULTS, atoms
from scipy.ndimage import label
from scipy.spatial import cKDTree


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def xyz(line):
    return [float(line[i : i + 8]) for i in (30, 38, 46)]


def pos(line):
    return line[21] + "_" + str(int(line[22:26]))


def tgt(pid):
    return "RibA" if pid.startswith("2") else "Asd"


def primary(pid):
    return "2BZ1" if pid.startswith("2") else "1T4B"


def ligmodel(pid):
    return "2BZ0" if pid.startswith("2") else "1GL3"


def fit(p, q):
    common = sorted(set(p) & set(q))
    X, Y = (np.array([c[i] for i in common]) for c in (p, q))
    mx, my = X.mean(0), Y.mean(0)
    u, s, v = np.linalg.svd((X - mx).T @ (Y - my))
    r = u @ np.diag([1, 1, np.linalg.det(u @ v)]) @ v
    trans = my - mx @ r
    rms = np.mean(np.sum((X @ r + trans - Y) ** 2, axis=1)) ** 0.5
    return r, trans, rms, len(common)


def data(pid):
    return [
        line
        for line in (INPUTS / (pid + ".pdb")).read_text(encoding="ascii").splitlines()
        if line.startswith("ATOM  ")
    ]


def getca(pid):
    return {pos(line): xyz(line) for line in data(pid) if line[12:16].strip() == "CA"}


def read_pockets(pid):
    with (P2RANK / (pid + ".pdb_predictions.csv")).open(encoding="utf-8") as f:
        return [
            {k.strip(): v.strip() for k, v in e.items()}
            for e in csv.DictReader(f, skipinitialspace=True)
        ]


def ctr(p):
    return np.array([float(p["center_" + a]) for a in "xyz"])


def minD(p, q):
    return cKDTree(np.atleast_2d(q)).query(np.atleast_2d(p))[0].min()


def access(coords, elems, centers, step, probe, offset, diagonal=False):
    # Distance to the nearest externally connected allowed probe center.
    radii = {k: v + probe for k, v in dict(C=1.70, N=1.55, O=1.52, S=1.80).items()}
    origin = coords.min(0) - 6 + offset * step
    size = np.ceil((coords.max(0) + 6 - origin) / step).astype(int) + 1
    allowed = np.ones(tuple(size), dtype=bool)
    for p, elem in zip((coords - origin) / step, elems):
        r = radii[elem] / step
        lo = np.ceil(p - r).astype(int)
        hi = np.floor(p + r).astype(int) + 1
        x, y, z = [(np.arange(a, b) - c) ** 2 for a, b, c in zip(lo, hi, p)]
        allowed[tuple(slice(a, b) for a, b in zip(lo, hi))] &= (
            x[:, None, None] + y[None, :, None] + z[None, None, :] >= r * r
        )
    islands, _ = label(allowed, structure=np.ones((3, 3, 3), dtype=int) if diagonal else None)
    ext = islands == islands[0, 0, 0]
    ds = []
    for c in centers:
        p = (c - origin) / step
        for reach in (3, 7, 14, 25, 45):
            lo = np.maximum(0, np.floor(p - reach / step).astype(int))
            hi = np.minimum(size, np.ceil(p + reach / step).astype(int) + 1)
            nodes = np.argwhere(ext[tuple(slice(a, b) for a, b in zip(lo, hi))])
            if len(nodes):
                d = np.linalg.norm((nodes + lo - p) * step, axis=1).min()
                if d < reach:
                    break
        ds.append(round(d, 2))
    return ds


def run(output_dir):
    rows = []
    pairs = []
    alignments = []
    for pid in PDB_IDS:
        ref = primary(pid)
        holo = ligmodel(pid)
        ca = getca(pid)
        rr, tr, rms, n = fit(ca, getca(ref))
        lr, lt, lrms, nl = fit(getca(holo), ca)
        alignments.append(
            dict(
                pdb=pid,
                ref=ref,
                common_CA=n,
                rmsd_A=round(rms, 3),
                ligand_source=holo,
                ligand_fit_CA=nl,
                ligand_fit_rmsd_A=round(lrms, 3),
            )
        )
        lines = data(pid)
        coords = np.array([xyz(line) for line in lines])
        elements = [line[76:78].strip() for line in lines]
        groups = {c: np.array([line[21] == c for line in lines]) for c in "AB"}
        with (P2RANK / (pid + ".pdb_residues.csv")).open(encoding="utf-8") as residues:
            assert len(ca) == len(list(csv.DictReader(residues)))
        near = {}
        for a, b in ["AB", "BA"]:
            dist = cKDTree(coords[groups[b]]).query(coords[groups[a]])[0]
            for line, d in zip((line for line in lines if line[21] == a), dist):
                near[pos(line)] = min(d, near.get(pos(line), 1e6))
        names = {pos(line): line[17:20] + str(int(line[22:26])) for line in lines}

        def aa(ks):
            return " ".join(
                k[0] + "." + names[k] for k in sorted(ks, key=lambda k: (k[0], int(k[2:])))
            )

        zones = (
            {31, 33, 53, 55, 56, 58, 62, 63, 64, 88, 98, 99, 103, 105}
            if pid.startswith("2")
            else {331, 333}
        )
        pil = {k for k in names if int(k[2:]) in zones}
        het = {
            k: np.array(
                [
                    xyz(line)
                    for line in atoms(holo)
                    if line.startswith("HETATM") and line[17:20].strip() == k
                ]
            )
            @ lr
            + lt
            for k in (["G2P", "ZN"] if pid.startswith("2") else ["NDP", "CYS"])
        }
        if pid.startswith("2"):
            het["ZN"] = np.array([xyz(line) for line in atoms(pid) if line[17:20].strip() == "ZN"])
        pockets = read_pockets(pid)
        centers = np.stack([ctr(p) for p in pockets])
        acc = {
            (probe, step): access(coords, elements, centers, step, probe, off)
            for step, off in [(0.50, 0), (0.35, 0.5)]
            for probe in (1.4, 2.0)
        }
        for ix, p in enumerate(pockets):
            c = centers[ix]
            ks = set(p["residue_ids"].split())
            assert ks <= set(ca)
            serials = set(map(int, p["surf_atom_ids"].split()))
            wall = np.array([xyz(line) for line in lines if int(line[6:11]) in serials])
            assert len(wall) == int(p["surf_atoms"])
            ka, kb = ([k for k in ks if k[0] == j] for j in "AB")
            inter = {k for k in ks if near[k] <= 5}
            both = bool(ka and kb)
            mapped = c @ rr + tr
            out = dict(
                target=tgt(pid),
                pdb=pid,
                rank=int(p["rank"]),
                score=p["score"],
                probability=p["probability"],
                center_x=c[0],
                center_y=c[1],
                center_z=c[2],
                A_res=len(ka),
                B_res=len(kb),
                two_chains="yes" if both else "no",
                direct_interface_res=len(inter),
                pilot_overlap=aa(ks & pil),
                pilot_dist_A=round(minD(c, [xyz(line) for line in lines if pos(line) in pil]), 2),
                d_chain_A=round(minD(c, coords[groups["A"]]), 2),
                d_chain_B=round(minD(c, coords[groups["B"]]), 2),
                d_GMPcPP="",
                d_ZN="",
                d_NDP="",
                d_CYS_adduct="",
                wall_GMPcPP="",
                wall_ZN="",
                wall_NDP="",
                wall_CYS_adduct="",
            )
            for k, v in het.items():
                tag = {"CYS": "CYS_adduct", "G2P": "GMPcPP"}.get(k, k)
                out["d_" + tag] = round(minD(c, v), 2)
                out["wall_" + tag] = round(minD(wall, v), 2)
            for (probe, step), arr in acc.items():
                out[f"ext_{probe}_grid_{step}"] = arr[ix]
            out.update(
                primary_frame=ref,
                aligned_x=round(mapped[0], 3),
                aligned_y=round(mapped[1], 3),
                aligned_z=round(mapped[2], 3),
                interface_5A=aa(inter),
                lining_A=aa(ka),
                lining_B=aa(kb),
            )
            rows.append(out)
            if pid != ref:
                for rp in read_pockets(ref):
                    rks = set(rp["residue_ids"].split())
                    d = float(np.linalg.norm(ctr(rp) - mapped))
                    jac = len(ks & rks) / len(ks | rks)
                    pairs.append(
                        dict(
                            target=tgt(pid),
                            primary=ref,
                            primary_rank=rp["rank"],
                            comparison=pid,
                            comparison_rank=p["rank"],
                            center_distance_A=round(d, 3),
                            common=len(ks & rks),
                            Jaccard=round(jac, 3),
                            common_residues=aa(ks & rks),
                        )
                    )
        print(pid, len(pockets), "pockets", flush=True)
    write(output_dir / "pockets.csv", rows)
    write(output_dir / "alignment.csv", alignments)
    write(
        output_dir / "comparisons.csv",
        sorted(
            pairs,
            key=lambda e: (
                e["primary"],
                int(e["primary_rank"]),
                e["comparison"],
                e["center_distance_A"],
            ),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=RESULTS)
    run(parser.parse_args().output_dir)
