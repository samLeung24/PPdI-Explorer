# PPdI-Explorer

This exploratory study covers five *Escherichia coli* proteins. It maps 63 candidate positions onto ten experimental structures, examines pockets in five RibA and Asd dimers and inventories 2,197 molecular structures cross-referenced with Drugs@FDA. No compounds have been docked or experimentally tested for disruption.

[Study guide and references](docs/study-guide.md) · [Contact report](reports/oligomer-contacts.html) · [Input data](data/README.md) · [Contributing](CONTRIBUTING.md)

## Structural results

With 5 Å cut-off, **60 of 63 candidate sites** contact another copy of the same protein in the primary structures. The numbers below are sites in contact divided by sites with coordinates. A site counts once even when multiple chains contact it.

| Gene | UniProt | Primary structure | Comparison structure |
| --- | --- | --- | --- |
| *aceE* | P0AFG8 | [2G25](https://www.rcsb.org/structure/2G25) · 24/24 | [1L8A](https://www.rcsb.org/structure/1L8A) · 16/17 |
| *acpS* | P24224 | [5VCB](https://www.rcsb.org/structure/5VCB) · 4/5 | [5VBX](https://www.rcsb.org/structure/5VBX) · 4/5 |
| *asd* | P0A9Q9 | [1T4B](https://www.rcsb.org/structure/1T4B) · 2/2 | [1GL3](https://www.rcsb.org/structure/1GL3) · 2/2 |
| *msbA* | P60752 | [7BCW](https://www.rcsb.org/structure/7BCW) · 16/18 | [5TV4](https://www.rcsb.org/structure/5TV4) · 3/18 |
| *ribA* | P0A7I7 | [2BZ0](https://www.rcsb.org/structure/2BZ0) · 14/14 | [2BZ1](https://www.rcsb.org/structure/2BZ1) · 13/14 |

The primary PDB entries came with the original site list. Comparison entries capture other experimental conditions. Seven AceE sites lack coordinates in 1L8A, and many MsbA side chains are incomplete in 5TV4. Contact counts alone cannot establish binding affinity or a drug effect.

**Explore the results.** Open `reports/oligomer-contacts.html` in a local browser to switch between 4, 5 and 6 Å cutoffs and inspect each gene. The report works offline. The [site summary](results/contacts/site_contacts.csv) and [individual chain measurements](results/contacts/site_by_chain.csv) are available as CSV.

## Step 1 · RibA and Asd pockets

[Explore the 55 predictions](reports/interface-pockets.html) · [Findings and reproduction instructions](docs/step-1-pockets.md) · [Pocket table](results/pockets/pockets.csv)

P2Rank identified an accessible RibA interface pocket in 2BZ1 and 2BZ0. The corresponding analysis of Asd identified a buried cavity in 1T4B and 1T4D. The saved [FTMap snapshot](results/pockets/ftmap-status.csv) shows five pending jobs. Open the HTML report locally to rotate the dimers and inspect each pocket.

## Analytical Pipeline

The pilot was verified with Python 3.12 and NumPy 2.3.5. From the repository root, create a virtual environment with `python -m venv .venv`. Activate it with `.\.venv\Scripts\Activate.ps1` in PowerShell or `source .venv/bin/activate` on macOS or Linux.

```sh
python -m pip install -r requirements.txt
python scripts/check_sites.py
python scripts/render_report.py
python -m unittest discover -s tests -v
```

The structural inputs are included in the project. The tests compare SHA-256 digests against separate manifests for [processed drug data](data/processed/checksums.txt) and [contact results](results/checksums.txt). They check the included 3D files in every checkout and rebuild files in a temporary directory. The two compound rebuilds skip when their local inputs or dependencies are missing.

## 3D drug structures

Start with [fda_rx_otc.sdf](data/processed/drug_structures/fda_rx_otc.sdf). It contains **1,411 conformers for 1,252 drug names** matched to prescription or over-the-counter products in Drugs@FDA. [Discontinued products](data/processed/drug_structures/fda_discontinued.sdf) account for another 419 structures. Both files open directly in an SDF reader.

Search the [index](data/processed/drug_structures/index.csv) by name, CAS, e-Drug3D ID or InChIKey. The [library guide](data/processed/drug_structures/README.md) documents the 900 Da cutoff, peptide exclusions, charge corrections and how to rebuild the files. The July 2026 e-Drug3D release limits coverage. FDA approval applies to products, and one name can have multiple stereoisomers. [Upstream terms](https://chemoinfo.ipmc.cnrs.fr/Terms_of_Use.html) require attribution and a license for commercial use.

## Pilot compound inventory

Follow the [drug download instructions](data/README.md#drug-snapshots) before running the commands below. This step only needs the Python standard library.

```sh
python scripts/build_inventory.py
python -m unittest discover -s tests -v
```

| Local file in `data/processed/compounds/` | Records | Definition |
| --- | ---: | --- |
| `drug_inventory.csv` | 2,197 | All source structures with application and ingredient evidence |
| `application_linked.sdf` | 1,918 | Linked to an approved original submission |
| `ingredient_matched.sdf` | 1,473 | Also matched an ingredient name on an Rx or OTC product |

Counts refer to structure records. Stereoisomers, drug components and metabolites complicate interpretation. Application linkage does not establish approval of an individual structure. The SDF subsets retain the original chemistry and still require chemical review.

## Working with the repository

- `data/` contains the site selection, provenance and input hashes. Source snapshots live in `data/raw/`.
- `data/processed/` contains the local pilot inventory in `compounds/`, the curated 3D library in `drug_structures/` and the prepared dimers in `pockets/`.
- `scripts/` contains the analyses, report generators and HTML templates.
- `results/` holds contact and pocket results and their checksums. Each analysis accepts `--output-dir` for exploratory runs.
- `reports/` holds the standalone contact and pocket viewers.
- `docs/` contains the scientific rationale, literature review and proposed experiments.
- `tests/` checks site mapping, missing coordinates, contact counts and reproducibility.

Git includes the curated 3D library and excludes the raw drug snapshots, pilot compound exports and historical pilot copies. See the [data guide](data/README.md) for attribution and reproducibility limits. No project license has been selected.
