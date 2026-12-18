"""Build a self-contained HTML contact report from the site summary."""

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "results/contacts/site_contacts.csv"
REPORT = ROOT / "reports/oligomer-contacts.html"


def render(source, destination):
    with source.open(encoding="utf-8-sig", newline="") as stream:
        sites = list(csv.DictReader(stream))
    data = json.dumps(sites, separators=(",", ":")).replace("<", r"\u003c")
    template = Path(__file__).with_name("contact_report.html").read_text(encoding="utf-8")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(template.replace("<!--CONTACT_DATA-->", data), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=SUMMARY)
    parser.add_argument("--output", type=Path, default=REPORT)
    args = parser.parse_args()
    render(args.input, args.output)
