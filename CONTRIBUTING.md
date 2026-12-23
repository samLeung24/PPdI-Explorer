# Contributing to PPdI

Start with the [study guide](docs/study-guide.md) and [data dictionary](data/README.md). Keep a change focused on one scientific question, data revision or software improvement.

## Before sharing a change

1. Identify the affected gene, accession and PDB assembly for structural changes. Explain the evidence for each new candidate site.
2. Keep source files unchanged. Record download dates, provenance and SHA-256 hashes when adding a new snapshot. Use `scratch/` for provisional output.
3. Run `python -m unittest discover -s tests -v` from the project root. Report skipped tests and the reason. For an inventory change, use the [original drug inputs](data/README.md#drug-snapshots). Screening rebuilds also need the pharmacokinetics table and local inventory.
4. Regenerate derived files from scripts. Run `python scripts/render_report.py` after a contact table change. For screening changes, compare `python scripts/build_screening_library.py --output-dir scratch/screening` outputs with the [saved files](data/processed/screening_library/README.md). Review differences before updating [processed data checksums](data/processed/checksums.txt) or [analysis results checksums](results/checksums.txt). Use repository-relative paths in both manifests.
5. Inspect the files selected for sharing. Keep private paths, credentials, temporary files and unreviewed third-party datasets out of the change.

## Review checklist

- State the question and summarize the change and its limitations.
- Specify the assembly, chain selection, coordinate coverage and contact threshold when relevant.
- Report the commands, Python and NumPy versions, test results and any changed counts.
- Cite primary sources for scientific claims. Distinguish structural contacts, binding affinity and experimentally demonstrated changes in oligomerization.
