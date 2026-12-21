"""Check the four main sites with more permissive diagonal grid paths and holo ligands."""

import argparse
from pathlib import Path

import numpy as np
from compare_pockets import access, ctr, data, read_pockets, write, xyz
from prepare_pockets import RESULTS, atoms


def run(output_dir):
    rows = []
    for pid, rank in [("2BZ1", 1), ("2BZ0", 3), ("1T4B", 3), ("1T4D", 3)]:
        ln = data(pid)
        center = ctr(read_pockets(pid)[rank - 1])
        native = [
            line
            for line in atoms(pid)
            if line.startswith("HETATM") and line[17:20].strip() in {"G2P", "ZN", "MG"}
        ]
        for lig in [False, True] if native else [False]:
            use = ln + native if lig else ln
            elems = [line[76:78].strip() for line in use]
            arr = np.array([xyz(line) for line in use])
            if lig:
                # Treat extra heavy atoms as 1.80 A excluded spheres in a conservative sensitivity test.
                elems[len(ln) :] = ["S"] * len(native)
            for rad in (1.4, 2.0):
                distance = access(arr, elems, [center], 0.30, rad, 0.25, diagonal=True)[0]
                row = dict(
                    pdb=pid,
                    pocket=rank,
                    include_native_ligand_atoms=len(use) - len(ln),
                    radius_A=rad,
                    grid_A=0.30,
                    connectivity=26,
                    nearest_exterior_A=distance,
                )
                print(row, flush=True)
                rows.append(row)
    write(output_dir / "sensitivity.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=RESULTS)
    run(parser.parse_args().output_dir)
