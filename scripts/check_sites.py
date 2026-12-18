"""Measure nearest heavy-atom contacts at the pilot's specified UniProt sites."""

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
TARGETS = ROOT / "data" / "targets.csv"
DEFAULT_OUT = ROOT / "results" / "contacts"

AMINO = dict(zip(
    "ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCEQGHILKMFPSTWYV", strict=True,
))
AMINO["MSE"] = "M"
HEAVY = dict(zip(
    "ARNDCEQGHILKMFPSTWYV",
    [5, 11, 8, 8, 6, 9, 9, 4, 10, 8, 8, 9, 8, 11, 7, 6, 7, 14, 12, 7], strict=True,
))
CUTOFFS = (4, 5, 6)


class Atom(NamedTuple):
    xyz: tuple[float, float, float]
    chain: str
    number: int
    residue: str
    name: str


def sequence(accession):
    lines = (RAW / "uniprot" / f"{accession}.fasta").read_text().splitlines()
    if not lines[0].startswith(">") or accession not in lines[0]:
        raise ValueError(f"Unexpected FASTA header for {accession}")
    return "".join(lines[1:])


def verify_chain(pdb, atoms, seq):
    """Find the best constant numbering offset and check known construct differences."""
    observed = {a.number: AMINO[a.residue] for a in atoms if a.name == "CA"}
    candidates = (
        (sum(0 < i + s <= len(seq) and seq[i + s - 1] == v for i, v in observed.items()), s)
        for s in range(-50, 51)
    )
    _, shift = max(candidates)
    if shift != int(pdb in {"2G25", "1L8A"}):
        raise ValueError(f"{pdb} unexpected numbering offset {shift}")
    changes = []
    for i, residue in observed.items():
        if not 0 < i + shift <= len(seq):
            raise ValueError(f"{pdb} residue {i} outside sequence")
        ref = seq[i + shift - 1]
        if ref != residue:
            changes.append((i, ref, residue))
    allowed = [(2, "K", "Q")] if pdb in {"1T4B", "1T4D"} else []
    if changes != allowed:
        raise ValueError(f"{pdb} unexpected sequence differences {changes}")
    return shift


def assembly(pdb, seq):
    """Read the deposited assembly. Chain and model rules apply to this pilot only."""
    protein = defaultdict(list)
    other, hetero = [], []
    model = 1
    with gzip.open(RAW / "pdb" / f"{pdb}.pdb1.gz", "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                model = int(line.split()[1])
            if not line.startswith(("ATOM  ", "HETATM")) or line[16] not in " A":
                continue
            res = line[17:20].strip()
            if res == "HOH" or line[76:78].strip() in {"H", "D"} or float(line[54:60]) <= 0:
                continue
            # Both 2BZ1 symmetry copies are called A in separate MODEL blocks.
            chain = line[21] if pdb != "2BZ1" else f"{line[21]}_{model}"
            xyz = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
            atom = Atom(xyz, chain, int(line[22:26]), res, line[12:16].strip())
            if line.startswith("HETATM") and res != "MSE":
                hetero.append(atom)
            elif pdb == "5VCB" and chain in {"d", "e", "f"}:
                other.append(atom)  # Holo-ACP partners are distinct from AcpS.
            elif line[26] != " ":
                raise ValueError(f"{pdb} needs insertion-code mapping")
            else:
                protein[chain].append(atom)
    expected = 3 if pdb in {"5VCB", "5VBX"} else 2
    if len(protein) != expected:
        raise ValueError(f"Expected {expected} target chains in {pdb}, found {len(protein)}")
    shifts = {verify_chain(pdb, atoms, seq) for atoms in protein.values()}
    if len(shifts) != 1:
        raise ValueError(f"Inconsistent offsets in {pdb}")
    return protein, other, hetero, shifts.pop()


def nearest(src, dst):
    if not src or not dst:
        return None, "", ""
    a = np.array([atom.xyz for atom in src])
    b = np.array([atom.xyz for atom in dst])
    d2 = np.sum((a[:, None, :] - b[None, :, :]) ** 2, axis=-1)
    i, j = np.unravel_index(d2.argmin(), d2.shape)
    mate = dst[j]
    label = f"{mate.chain}/{mate.residue}{mate.number}/{mate.name}"
    return float(np.sqrt(d2[i, j])), src[i].name, label


def fmt(distance):
    return "" if distance is None else f"{distance:.3f}"


def audit(pdb, sites, seq):
    protein, other, hetero, offset = assembly(pdb, seq)
    partners = {
        ch: [atom for c, atoms in protein.items() if c != ch for atom in atoms]
        for ch in protein
    }
    ca_partners = {ch: [a for a in atoms if a.name == "CA"] for ch, atoms in partners.items()}
    for site in sites:
        index = int(site[:-1])
        pos = index - offset
        if not 0 < index <= len(seq) or site[-1] != seq[index - 1]:
            raise ValueError(f"{pdb} site {site} does not match UniProt")
        for ch in sorted(protein):
            src = [atom for atom in protein[ch] if atom.number == pos]
            if any(AMINO[a.residue] != site[-1] for a in src):
                raise ValueError(f"{pdb} chain {ch} differs at {site}")
            d, atom, partner = nearest(src, partners[ch])
            ca, _, _ = nearest([a for a in src if a.name == "CA"], ca_partners[ch])
            dh, _, hetid = nearest(src, hetero)
            da, _, acpid = nearest(src, other)
            coverage = "partial" if len(src) < HEAVY[site[-1]] else "complete"
            yield dict(
                pdb=pdb, site=site, pdb_position=pos, chain=ch,
                atom_coverage=coverage if src else "unresolved", homomer_A=fmt(d),
                contact_5A="" if d is None else ("yes" if d <= 5 else "no"),
                site_atom=atom, partner_atom=partner, nearest_CA_CA_A=fmt(ca),
                other_protein_A=fmt(da), ACP_atom=acpid, nonwater_hetero_A=fmt(dh),
                hetero_atom=hetid, _raw=d,
            )


def compact(rows, role):
    # Count copies using full precision. Each site contributes at most one hit per structure.
    ds = [r["_raw"] for r in rows if r["_raw"] is not None]
    values = dict(
        pdb=rows[0]["pdb"], pdb_position=rows[0]["pdb_position"],
        observed_copies=len(ds), total_copies=len(rows),
        partial_copies=sum(r["atom_coverage"] == "partial" for r in rows),
        closest_A=fmt(min(ds)) if ds else "", farthest_A=fmt(max(ds)) if ds else "",
    )
    for cutoff in CUTOFFS:
        values[f"within_{cutoff}A"] = sum(d <= cutoff for d in ds) if ds else ""
    return {f"{role}_{k}": v for k, v in values.items()}


def write_csv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        fields = [k for k in rows[0] if not k.startswith("_")]
        writer = csv.DictWriter(fh, fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def run(output_dir):
    details, summary = [], []
    with TARGETS.open(encoding="utf-8-sig", newline="") as fh:
        targets = list(csv.DictReader(fh))
    for target in targets:
        gene, accession = target["gene"], target["accession"]
        seq = sequence(accession)
        sites = target["sites"].split(";")
        if len(sites) != len(set(sites)):
            raise ValueError(f"Duplicate sites for {gene}")
        by_site = {site: dict(gene=gene, accession=accession, uniprot_site=site) for site in sites}
        for role, key in (("primary", "pdb"), ("comparison", "comparison")):
            by_copy = defaultdict(list)
            for row in audit(target[key], sites, seq):
                details.append(dict(gene=gene, accession=accession, **row))
                by_copy[row["site"]].append(row)
            for site in sites:
                by_site[site].update(compact(by_copy[site], role))
        summary.extend(by_site.values())
    output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(output_dir / "site_contacts.csv", summary)
    write_csv(output_dir / "site_by_chain.csv", details)
    print(f"{len(summary)} sites, {len(details)} chain observations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    run(parser.parse_args().output_dir)
