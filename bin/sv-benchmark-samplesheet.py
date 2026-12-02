#!/usr/bin/env python3
"""Combine published SV calling samplesheets for Truvari benchmarking."""

import argparse
import csv
from pathlib import Path
import sys


def read_callsets(sheet):
    with sheet.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"sample", "vcf"}.issubset(reader.fieldnames or []):
            raise ValueError(f"{sheet} must have sample and vcf columns")
        for row in reader:
            sample = row.get("sample")
            if not sample or not row.get("vcf"):
                raise ValueError(f"{sheet}:{reader.line_num} needs a sample and VCF path")
            vcf = (sheet.parent / row["vcf"]).absolute()
            if not vcf.is_file():
                raise ValueError(f"Missing VCF: {vcf}")
            caller = row.get("caller") or vcf.name.rsplit(".vcf", 1)[0]
            yield {
                "sample": sample,
                "label": row.get("label") or sample,
                "caller": caller,
                "vcf": vcf,
                "technology": row.get("technology") or "",
                "settings": row.get("settings") or "",
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samplesheets", nargs="+", type=Path, help="Published samplesheet.csv or callsets.csv files")
    args = parser.parse_args()
    try:
        rows = [row for sheet in args.samplesheets for row in read_callsets(sheet)]
        if not rows:
            raise ValueError("The supplied CSVs contain no callsets")
        keys = set()
        for row in rows:
            key = row["label"], row["caller"], row["settings"]
            if key in keys:
                settings = f" and settings '{row['settings']}'" if row["settings"] else ""
                raise ValueError(f"Duplicate caller '{row['caller']}' for label '{row['label']}'{settings}")
            keys.add(key)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))

    columns = ["sample", "label", "caller", "vcf", "technology"]
    if any(row["settings"] for row in rows):
        columns.append("settings")
    writer = csv.DictWriter(sys.stdout, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
