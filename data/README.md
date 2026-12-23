# Data and methods

Paths are relative to the repository root. [Input checksums](source_checksums.txt) cover 23 source files. [Processed data checksums](processed/checksums.txt) cover the initial inventory, FDA matches, expanded screening files and prepared dimers. [Results checksums](../results/checksums.txt) cover the two contact tables, 14 pocket tables and [screening counts](../results/screening/library_counts.csv). The mutable FTMap job status is excluded. Rebuilding the reports from the saved data works offline.

## Site selection

[targets.csv](targets.csv) contains the five candidate lists supplied for this pilot. `pdb` denotes the original structure and `comparison` denotes a second structure of the same protein. The `sites` field uses semicolon-separated, one-based UniProt positions with the amino acid after the number. For example, `180H` is histidine 180. The original candidate selection method is unspecified. These lists cover selected positions only.

## Structural sources

- [RCSB Protein Data Bank](https://www.rcsb.org/) provided biological assembly 1, saved as `data/raw/pdb/<PDB>.pdb1.gz`. The download pattern is `https://files.rcsb.org/download/<PDB>.pdb1.gz`. The [study guide](../docs/study-guide.md) links the ten contact-analysis entries. [1T4D](https://www.rcsb.org/structure/1T4D) provides an additional Asd structure for Step 1.
- [UniProtKB](https://www.uniprot.org/) provided the five *E. coli* K-12 reference sequences in `data/raw/uniprot/` via `https://rest.uniprot.org/uniprotkb/<accession>.fasta`. Credit the UniProt Consortium and cite the relevant PDB depositors when reusing these data. See the [UniProt licensing information](https://www.uniprot.org/help/license) and [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies).

### How a contact is counted

For each selected residue on each target chain, find the shortest Euclidean distance between a heavy atom of that residue and a heavy atom on another copy of the same protein. A site qualifies at a given cutoff when at least one copy meets the inclusive threshold. Test full-precision distances before rounding. The number of qualifying sites in a structure is the number of rows whose corresponding `within` count is positive.

- The parser keeps positive-occupancy atoms with blank or A alternate locations. It excludes waters, hydrogen and deuterium, and treats MSE as methionine.
- A constant offset aligns observed Cα residues to the reference sequence. AceE PDB positions are one below UniProt positions. The 1T4B construct has K2Q.
- The two 2BZ1 MODEL records represent separate assembly copies. In 5VCB, chains d, e and f are holo-ACP partners and are excluded from AcpS self-contacts.
- A missing residue has no measured distance. Partial atom coverage can make the shortest observed distance longer. The primary and comparison structures do not constitute a controlled drug experiment.

### Output fields

| Table | Unit of observation | Fields |
| --- | --- | --- |
| [site_contacts.csv](../results/contacts/site_contacts.csv) | One candidate position | `primary_` and `comparison_` columns give PDB positions, observed and partial copy counts, closest and farthest distances, and the number of copies within each cutoff. Blank counts denote unresolved sites. |
| [site_by_chain.csv](../results/contacts/site_by_chain.csv) | One position per structure and target chain | `homomer_A` is the closest intersubunit distance. `site_atom` and `partner_atom` identify the pair. `nearest_CA_CA_A` uses Cα only. `other_protein_A` measures proximity to ACP. `nonwater_hetero_A` can include ions or additives. |

All distance columns ending in `_A` use ångströms. The script targets the deposited assemblies in this pilot. Check model, chain and numbering conventions before adding structures.

## Step 1 pocket inputs

[prepare_pockets.py](../scripts/prepare_pockets.py) turns the five assembly files for RibA and Asd into [protein-only dimers](processed/pockets/). The [manifest](processed/pockets/manifest.csv) records source and output hashes, residue counts and MSE conversions. The [dataset](processed/pockets/five.ds) resolves filenames relative to its own folder. See the [pocket analysis](../docs/step-1-pockets.md) for preparation details, P2Rank settings, solvent checks and the optional online FTMap retrieval step.

## Drug snapshots

The drug builders use snapshots in `data/raw/` and write to these folders.

- `data/processed/compounds/` for the local pilot inventory and two SDF subsets from [build_inventory.py](../scripts/build_inventory.py).
- `data/processed/drug_structures/` for the [FDA-matched 3D library](processed/drug_structures/README.md) and its index from [build_drug_structures.py](../scripts/build_drug_structures.py).
- `data/processed/screening_library/` for the [combined library and metabolite subset](processed/screening_library/README.md) from [build_screening_library.py](../scripts/build_screening_library.py). This builder also writes `results/screening/library_counts.csv` for the comparison of distinct names, CAS numbers and structures.

For a rebuild, create the two local input folders below. Preserve the pilot ZIP under its original name.

| Source | Destination | Required files |
| --- | --- | --- |
| [e-Drug3D, July 2026](https://chemoinfo.ipmc.cnrs.fr/edrug3d.html) | `data/raw/edrug3d/` | [e-Drug3D_2197.sdf](https://chemoinfo.ipmc.cnrs.fr/DOWNLOAD/MOLDB/e-Drug3D_2197.sdf) and [e-Drug3D_2197_RD.txt](https://chemoinfo.ipmc.cnrs.fr/DOWNLOAD/MOLDB/e-Drug3D_2197_RD.txt) |
| [e-Drug3D pharmacokinetics table](https://chemoinfo.ipmc.cnrs.fr/edrug3d.html) | `data/raw/edrug3d/` | `e-Drug3D_2197_PK.txt` for the expanded library |
| [Drugs@FDA data files](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files) | `data/raw/fda/` | `drugsatfda.zip` kept compressed. The pilot ZIP contains tables dated 2026-12-15. |
| [Drugs@FDA download](https://www.fda.gov/media/89850/download?attachment) | `data/raw/fda/` | `drugsatfda_2026-12-18.zip` for the curated library. Retrieved 2026-12-21, with tables dated 2026-12-17. The download URL changes content over time. |

The screening builder reads parent IDs from `Is_a_Metabolite` in the pharmacokinetics table. It also needs the registration table, raw SDF, local `drug_inventory.csv` and the included FDA-matched SDF and index. Generate a missing inventory with `python scripts/build_inventory.py`, then run `python scripts/build_screening_library.py`. The pharmacodynamics table `e-Drug3D_2197_PD.txt` remains optional. The source collection is credited to Dominique Douguet and colleagues. See [Pihan et al.](https://doi.org/10.1093/bioinformatics/bts186) and [Douguet](https://doi.org/10.1021/acsmedchemlett.7b00462).

The FDA download changes over time. The current file may differ from the pilot. Reproducing the exact inventory requires the matching snapshot, which may be unavailable from a live link. Compare checksums before interpreting changes. For a new snapshot, record its date and write exploratory output to `scratch/` with `python scripts/build_inventory.py --output-dir scratch/compounds`.

The inventory joins application numbers to original submissions flagged AP. Rx and OTC status codes are 1 and 2. An ingredient match requires the e-Drug3D name to appear as a bounded phrase in the same product's active ingredient field. The example columns show one representative product. Use the e-Drug3D ID for joins because names and CAS identifiers can repeat. See the [five classification groups](../docs/study-guide.md#library-and-reproducibility).

The SDF and registration table downloaded again on 2026-12-21 matched the pilot hashes. Raw downloads and the pilot exports in `data/processed/compounds/` stay local. The [FDA matching guide](processed/drug_structures/README.md) and [screening guide](processed/screening_library/README.md) describe the included structures, attribution and reuse conditions.
