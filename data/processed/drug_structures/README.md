# FDA product-linked 3D structures

For the weekly report, use the [expanded screening library](../screening_library/README.md). It combines the 1,411 Rx/OTC structures below with 203 additional active metabolites. The FDA-only index preserves the original selection reasons, including `no application` for those metabolites.

| File | Structures | Distinct source names | Coverage |
| --- | ---: | ---: | --- |
| [fda_rx_otc.sdf](fda_rx_otc.sdf) | 1,411 | 1,252 | At least one matching prescription or over-the-counter product |
| [fda_discontinued.sdf](fda_discontinued.sdf) | 419 | 341 | Matches confined to discontinued products |
| [index.csv](index.csv) | 2,197 | | One row per source structure, including the 367 excluded records |

Find a name or InChIKey in the index. `selection` gives the filename or exclusion reason. `record` counts from 1 within that file. The title starts with the stable `eDrug3D_ID`. For example, ibuprofen has two stereoisomers, D0423 and D1152, with the same CAS number. Each has its own InChIKey and one source conformer.

The source supplies modeled 3D coordinates in ångströms. FDA approval applies to the product. Salts, mixtures, protonation states and individual stereoisomers may differ from the supplied structure. Check these before use. Product status is a snapshot and cannot establish availability or continuing approval.

## Selection

The [builder](../../../scripts/build_drug_structures.py) joins e-Drug3D application numbers to [Drugs@FDA](https://www.fda.gov/drugs/drug-approvals-and-databases/drugsfda-data-files). It requires an approved original submission (`ORIG`, `AP`) for an NDA or ANDA. It joins the ingredient and marketing status on both application and product number. It favors Rx or OTC over discontinued matches, then exact names and then NDAs. The index shows one qualifying product per match.

- `exact` matches a whole active ingredient, including a component of a combination. `form` allows specified suffixes or a sodium prefix. `alias` uses eight explicit name pairs. For example, D1502 is labeled CEFTAROLINE in the source, but its connectivity and stereochemistry match [ceftaroline fosamil](https://pubchem.ncbi.nlm.nih.gov/compound/9852981). The [Xermelo label](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=f11c21f8-f725-445e-b38e-1e4c5b05bcc6) describes telotristat ethyl as the etiprate salt.
- The registration check excluded 205 records without application links, 74 without a matching original approval and 19 without an eligible ingredient match. Unmatched names can include synonyms, metabolites and components of biologics.
- The working definition uses an average molecular weight (`mw`) below 900 Da, informed by the [NIH small-molecule guide](https://seed.nih.gov/sites/default/files/2024-03/Regulatory-Knowledge-Guide-for-Small-Molecules.pdf). This project cutoff applies to the source structure. It excluded 58 matched records. A release-specific list in the builder excluded 11 more short peptides and peptide drugs. Some peptidomimetics remain.

The July 2026 source limits coverage, even with a later FDA table. The original [pilot inventory](../../../docs/study-guide.md#library-and-reproducibility) uses broader text matches and retains large molecules and peptides.

## Chemistry checks

The export standardizes SDF titles, the 3D flag and V2000 headers. Atom order, coordinates, isotope labels and bonds are preserved. The `status` tag comes from e-Drug3D. Use `marketing_status` for the FDA product.

The `charge_repair` field identifies 23 records where the charge table omitted nitrogen charges already present in the atom lines. In D0271, a separate source error assigned +15 to a four-bonded carbon. Setting that carbon to neutral gives the InChIKey of [isosorbide dinitrate, PubChem CID 6883](https://pubchem.ncbi.nlm.nih.gov/compound/6883). The raw SDF remains unchanged.

The builder checks finite coordinates, distinct atom positions and variation along the z axis. RDKit reads and sanitizes each normalized structure, checks for one connected component with 3D coordinates and computes molecular weight and a unique standard InChIKey. These checks do not validate every stereochemical assignment or select a physiological charge state.

## Sources and reuse

Downloaded 2026-12-21. [e-Drug3D](https://chemoinfo.ipmc.cnrs.fr/edrug3d.html) release 2197 supplies coordinates and registrations. The FDA posted the ZIP on 2026-12-18 with tables dated 2026-12-17. The [input hashes](../../source_checksums.txt) and [processed data hashes](../checksums.txt) identify the exact files.

Credit Dominique Douguet and colleagues, IPMC, CNRS and Université Côte d’Azur (Université Nice Sophia Antipolis). See [Pihan et al., 2012](https://doi.org/10.1093/bioinformatics/bts186) and [Douguet, 2018](https://doi.org/10.1021/acsmedchemlett.7b00462). [Section 6 of the source terms](https://chemoinfo.ipmc.cnrs.fr/Terms_of_Use.html) requires attribution and a separate license for commercial use. Keep this notice with the files.

## Rebuild

To read the files, no setup is necessary. To regenerate them, install the [local inputs](../../README.md#drug-snapshots) and use Python 3.12 and Node.js 24 with RDKit.js. From the project root in PowerShell, run

```powershell
npm install --prefix scratch --no-save --ignore-scripts "@rdkit/rdkit@2026.9.3"
$env:NODE_PATH = (Resolve-Path scratch/node_modules).Path
python scripts/build_drug_structures.py --output-dir scratch/structures
python -m unittest discover -s tests -v
```

For macOS or Linux, set `export NODE_PATH="$PWD/scratch/node_modules"` instead. Omitting `--output-dir` writes the SDF files and index to `data/processed/drug_structures/`. The FDA URL updates in place. The pilot archive supplied with `--fda data/raw/fda/drugsatfda.zip` also reproduced all three files byte for byte.
