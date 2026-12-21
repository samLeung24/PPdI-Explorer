# RibA and Asd homodimer pockets

**Prioritize RibA 2BZ1 pocket 1 for follow-up.** It is accessible in the static dimer and recurs as 2BZ0 pocket 3. For Asd, no comparably strong, accessible interface pocket emerged outside the cofactor region. These are P2Rank predictions with an independent geometric access check. FTMap is pending. No drug was docked, and the results do not show whether binding would weaken or stabilize either dimer.

[Rotate the five dimers](../reports/interface-pockets.html) · [All 55 predictions](../results/pockets/pockets.csv) · [Cross-structure comparisons](../results/pockets/comparisons.csv) · [FTMap status](../results/pockets/ftmap-status.csv)

## Main sites

Coordinates refer to the prepared A/B receptor for each PDB, in Å. A/B counts give the number of P2Rank lining residues from each subunit. The exterior gap measures how close a water-sized probe from outside the dimer can get to the center in a static model. Smaller gaps indicate better access.

| Target | Pocket | P2Rank score | Probability | A/B | Center (x, y, z) | Exterior gap |
|---|---|---:|---:|---:|---|---:|
| RibA | [2BZ1](../data/processed/pockets/2BZ1.pdb) #1 | 21.54 | 0.871 | 15/16 | 25.05, 27.49, 10.97 | 0.20 Å |
| RibA | [2BZ0](../data/processed/pockets/2BZ0.pdb) #3 | 8.59 | 0.459 | 12/11 | 26.57, 11.45, −89.97 | 0.15 Å |
| Asd | [1T4B](../data/processed/pockets/1T4B.pdb) #3 | 10.10 | 0.543 | 10/8 | −25.67, 71.29, −30.92 | 10.88 Å |
| Asd | [1T4D](../data/processed/pockets/1T4D.pdb) #3 | 6.06 | 0.300 | 5/4 | 61.20, 23.13, 4.62 | 11.01 Å |
| Asd | [1GL3](../data/processed/pockets/1GL3.pdb) | — | — | — | No corresponding #3 cavity within 5 Å of the aligned 1T4B center | — |

### RibA

The two lead centers are 1.74 Å apart after fitting the dimers. They share 22 chain-specific lining residues, including **D31, E53, L98 and L99 on both chains** from the original site list. The 2BZ1 site also includes L55, D58 and Y88 on both chains. Its center lies 3.60 and 3.45 Å from the nearest A and B atoms respectively. Seventeen of the 31 lining residues contact the other subunit within 5 Å.

The lead center in 2BZ0 is 11.60 Å from GMPcPP and 14.89 Å from Zn. The closest pocket surface atom is only 4.86 Å from GMPcPP, so the pocket edge warrants a nucleotide-competition check. In contrast, the two highest-ranked sites in 2BZ0 sit within 1.6 Å of the analogue and each has a single-chain lining. The [RibA structural paper](https://pubmed.ncbi.nlm.nih.gov/16115872/) provides the catalytic context.

The accessible secondary region near D58 and S62 splits into 2BZ1 pockets 4 and 5 (0.163 and 0.162) and appears as 2BZ0 pocket 4 (0.349). Keep this lower priority. The [deposited structure](https://www.rcsb.org/structure/2BZ1) documents crystallization additives in this region.

### Asd

The 1T4B and 1T4D pocket 3 centers agree within 0.28 Å. Both include S225, L226, V268 and G269 from each chain. Both structures carry K2Q. The closest 1GL3 prediction is 9.20 Å away after alignment. Static burial and the lack of a matching pocket in the [liganded structure](https://pubmed.ncbi.nlm.nih.gov/11724560/) make direct entry into the preformed dimer uncertain.

None of the 46 Asd predictions lists R331 or R333. The nearest center to either residue is 7.05 Å away (1T4B #16, probability 0.005). In 1T4B, pockets 1 and 2 receive just two lining residues from the minority chain and lie 2.11 and 2.15 Å from aligned cofactor atoms. Treat them as likely catalytic-region sites. An accessible site around **W155, K281 and F341** recurs on both chains in 1T4B #15, 1T4D #10 and 1GL3 #11. Its probabilities of 0.010, 0.029 and 0.014 give little support for screening it without corroborating probe data.

## FTMap jobs

At 07:35 UTC on 21 December 2026, all five guest jobs showed pre-docking minimization (l.m) with no reported job error. [FTMap](https://ftmap.bu.edu/nousername.php) posted a cluster issue. No probe clusters were available. A pending result is not evidence against a pocket. If needed, enter [guest mode](https://ftmap.bu.edu/nousername.php) before opening the job links. Public submissions are subject to FTMap’s noncommercial-use condition.

| RibA | Asd |
|---|---|
| [2BZ1 · 191490](https://ftmap.bu.edu/jobdetail.php?job=191490) | [1T4B · 191489](https://ftmap.bu.edu/jobdetail.php?job=191489) |
| [2BZ0 · 191491](https://ftmap.bu.edu/jobdetail.php?job=191491) | [1T4D · 191492](https://ftmap.bu.edu/jobdetail.php?job=191492) |
| | [1GL3 · 191493](https://ftmap.bu.edu/jobdetail.php?job=191493) |

All jobs used chains A B and standard [FTMap organic probes](https://ftmap.bu.edu/serverhelp.php). 1T4B was submitted by PDB ID, the others by coordinate file. Only public structure data were submitted. Processed FTMap receptor files were unavailable for independent verification. A future comparison should inspect the probe-cluster strength, position and contacts to both chains, particularly for RibA #1 and the weak exposed Asd site.

## Methods and checks

- [Preparation](../scripts/prepare_pockets.py) used biological assembly 1 of each PDB, including the A/B pair of 1T4D. In 2BZ1, models 1 and 2 became chains A and B. Six MSE residues were represented as MET with sulfur at the original selenium position. Both RibA entries lack the C-terminal segment and include only the backbone N of G174, which was omitted. 2BZ0 chain A also lacks 117–121. No loops were built. Mapping used protein heavy atoms only. The [manifest](../data/processed/pockets/manifest.csv) records input hashes and counts.
- [P2Rank 2.5.1](https://github.com/rdk/p2rank/releases/tag/2.5.1) ran with its default model and Java 21. The first run used fallback chemical dictionaries. A second with network access produced byte-identical pocket and residue tables for all five inputs. The [prediction files and PyMOL and ChimeraX views](../results/pockets/p2rank/) include single-chain sites. Of 55 pockets, 31 have residues from both chains. For 23 of these, each chain has a heavy atom within 5 Å of the center. Neither criterion establishes affinity. P2Rank probabilities concern ligand-binding site prediction, not dimer disruption.
- [Comparison](../scripts/compare_pockets.py) uses a least-squares fit of common A-to-A and B-to-B Cα positions. [RMSDs](../results/pockets/alignment.csv) quantify alignment uncertainty. Ligand distances use 2BZ0 GMPcPP or 1GL3 NDP aligned onto each receptor. Zn distances use each RibA entry’s own metals. Distances prefixed with d_ start at the pocket center, wall_ at the closest P2Rank surface atom. The 1GL3 cysteine adduct occurs on A only.
- The geometric test expands C, N, O and S radii of 1.70, 1.55, 1.52 and 1.80 Å by a 1.4 or 2.0 Å probe radius. It measures distance to the nearest allowed probe center connected to the exterior via face-adjacent grid points. The table uses 1.4 Å on a 0.35 Å grid. Repeating at 0.50 Å and [allowing diagonal paths at 0.30 Å](../results/pockets/sensitivity.csv) preserved the conclusion. Restoring deposited Zn in 2BZ1 and Zn, Mg and GMPcPP in 2BZ0 as conservative 1.8 Å excluded spheres also preserved access. This checks static geometry. Protein motion, drug shape and binding energetics remain unresolved.

## Reproduce Step 1

Use Python 3.12 with the repository [requirements](../requirements.txt). Run these commands from the PPdI root. The included P2Rank tables and FTMap status snapshot allow an offline rebuild.

```sh
python scripts/prepare_pockets.py
python scripts/compare_pockets.py
python scripts/pocket_sensitivity.py
python scripts/render_pockets.py
```

The first three scripts accept `--output-dir` to write checks into a separate directory. The viewer accepts `--output`. These options redirect the output of one script. Each script reads its inputs from the standard repository locations.

To repeat the prediction itself, install Java 21 and P2Rank 2.5.1 outside Git. Use the default model and the [five-structure dataset](../data/processed/pockets/five.ds). Comparing a new run in `scratch/` preserves the saved tables.

```sh
prank predict -threads 3 -o scratch/p2rank-check data/processed/pockets/five.ds
```

Compare the ten prediction and residue CSVs against [results/pockets/p2rank](../results/pockets/p2rank/). The [PyMOL and ChimeraX scripts](../results/pockets/p2rank/visualizations/) load files relative to their visualizations directory. Run them from there.

The [FTMap retrieval script](../scripts/fetch_ftmap.py) checks the five existing guest jobs only when run. No follow-up is scheduled. Running `python scripts/fetch_ftmap.py` contacts FTMap and updates the status snapshot. It caches any available mapping PDBs in the ignored `data/raw/ftmap/` directory. With `--offline` it only processes cached PDBs. If results become available, review `results/pockets/ftmap-sites.csv` and run `python scripts/render_pockets.py` to update the viewer.
