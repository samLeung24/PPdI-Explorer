# PPdI-Explorer screening library

Use [screening_library.sdf](screening_library.sdf) for **1,614 candidate structures** and [screening_library.csv](screening_library.csv) for their identities and selection evidence. The combined SDF already includes the [203 additional active metabolites](active_metabolites.sdf). Appending that subset would duplicate them.

The [weekly report counts](../../../results/screening/library_counts.csv) compare group 1 of the initial inventory with the expanded library. The two sets overlap.

| Library or region | Unique source names | Unique CAS numbers | Distinct structures |
| --- | ---: | ---: | ---: |
| Initial FDA-matched library | 1,314 | 1,320 | 1,473 |
| Initial only | 68 | 68 | 68 |
| Both libraries | 1,246 | 1,252 | 1,405 |
| Filtered only | 167 | 191 | 209 |
| **Filtered small-molecule library** | **1,413** | **1,443** | **1,614** |

The Venn diagram compares source names, CAS numbers and e-Drug3D IDs independently. Each label counts distinct values. The diagram uses schematic areas. Full InChIKeys distinguish all 1,614 structures. The CAS field comes from the source and may cover more than one stereoisomer. Several metabolites can share the same source name.

## How the groups were selected

- **FDA-matched ingredients.** The filter starts with records marked `fda_rx_otc.sdf` in the [source index](../drug_structures/index.csv). These 1,411 structures have 1,252 names and 1,258 CAS numbers. Relative to the initial library, the filters removed 54 structures at or above 900 Da, seven additional peptides and seven ingredient mismatches. Alternate ingredient names recovered six additional matches.
- **Active metabolites without an application link.** The July 2026 [e-Drug3D](https://chemoinfo.ipmc.cnrs.fr/edrug3d.html) pharmacokinetics table identifies active metabolites through the parent IDs in `Is_a_Metabolite`. We checked those links for every one of the 205 records with zero applications. The same molecular weight and peptide filters retained 203 structures, 161 names and 185 CAS numbers. D1535 (M FIDAXOMICIN, 987.961 Da) and D1582 (M LINACLOTIDE, 1,361.575 Da) exceeded the mass cutoff.
- **No double counting.** The FDA-matched group already contains 74 structures that e-Drug3D labels as metabolites. Each stays in that group only. The newly added group has no application link of its own. We applied no additional parent marketing-status filter. The 419 structures that only matched discontinued products remain outside this library.
- **Interpretation.** The 209 structures unique to the filtered library comprise six additional FDA matches and 203 metabolites. The group assignment tracks the evidence for inclusion. [FDA approval](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files) applies to products. Activity of a metabolite cannot establish FDA approval or binding to RibA or Asd.

## Files and evidence

- [Combined SDF](screening_library.sdf) and [CSV](screening_library.csv) follow the same order. The first 1,411 records match the order in [fda_rx_otc.sdf](../drug_structures/fda_rx_otc.sdf). The 203 additions follow in e-Drug3D ID order. The SDF tag `screening_group` corresponds to the CSV field `group`.
- [Additional metabolites](active_metabolites.sdf) contains only the new records. The CSV flag `source_metabolite` covers both groups. Space-separated `parent_IDs` correspond in order to the names separated by `|` in `parent_names`. Different IDs can share a parent name.
- [Metabolite audit](unlinked_metabolites.csv) lists all 205 metabolites without an application link and the decision for each. The `source_selection` column preserves the earlier FDA matching result. Use `in_filtered` to identify inclusion in the expanded library.
- [Input hashes](input_hashes.txt) record eight dependencies, including the two upstream builders. [Processed checksums](../checksums.txt) cover these five output files. [Result checksums](../../../results/checksums.txt) cover the comparison table.

The source coordinates are modeled. The builder uses PPdI's existing normalization and charge repairs. RDKit validated all 1,614 structures as single connected molecules with 3D coordinates, distinct InChIKeys and masses matching the source index. The builder uses those recorded keys and masses. Ligand preparation and experimental validation remain open.

## Rebuild

Use a Conda environment with Python 3.12 or later from the repository root. The [builder](../../../scripts/build_screening_library.py) uses the standard library and the included FDA-matched files. It needs the original e-Drug3D SDF, registration and pharmacokinetics tables and the local inventory. See the [snapshot guide](../../README.md#drug-snapshots). If the inventory is absent, run `python scripts/build_inventory.py` using the original FDA snapshot.

```sh
python scripts/build_screening_library.py
python -m unittest discover -s tests -v
```

By default the builder writes the five library files here and the count table in `results/screening/`. To preview a regeneration without replacing the repository copies, run `python scripts/build_screening_library.py --output-dir scratch/screening`. This writes all six files together. Compare changes before revising either checksum manifest.

## Sources and reuse

Credit Dominique Douguet and colleagues, IPMC, CNRS and Université Côte d’Azur (Université Nice Sophia Antipolis). See [Pihan et al. (2012)](https://doi.org/10.1093/bioinformatics/bts186) and [Douguet (2018)](https://doi.org/10.1021/acsmedchemlett.7b00462). [e-Drug3D terms of use](https://chemoinfo.ipmc.cnrs.fr/Terms_of_Use.html) require attribution and a separate license for commercial use. Keep this notice with the data. The PPdI comparisons use Drugs@FDA snapshots with tables dated 15 and 17 December 2026.
