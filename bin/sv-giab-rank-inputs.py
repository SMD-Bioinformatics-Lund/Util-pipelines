#!/usr/bin/env python3
"""Prepare matching HG002 annotation, benchmark and rank-report inputs from frozen merged VCFs."""

import argparse
import csv
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "modules/local/query_ids/bin"))
from query_ids import open_vcf


def check_sample(vcf, sample):
    with open_vcf(vcf) as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                if line.rstrip("\r\n").split("\t")[9:] != [sample]:
                    raise ValueError("A selected VCF header does not match the single HG002 sample in its CSV row")
                return
            if not line.startswith("#"):
                break
    raise ValueError("A selected VCF lacks a #CHROM header")


def prepare(sheet, outdir, annot, bench, labels, reuse_benchmark, reuse_annot):
    seen = set()
    queries, ranks = [], []
    with sheet.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"sample", "vcf"} <= set(reader.fieldnames or ()):
            raise ValueError("Supply the merged VCF sheet with sample and vcf columns")
        for row in reader:
            sample = row["sample"]
            if sample not in ("HG002", "NA24385"):
                continue
            label = row.get("label") or sample
            if labels and label not in labels:
                continue
            if label in seen:
                raise ValueError("Give each selected HG002 query a unique annotation label")
            seen.add(label)
            caller = row.get("caller") or "merged"
            settings = row.get("settings") or ""
            if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", s) for s in (label, caller, settings) if s):
                raise ValueError("Invalid callset label, caller or settings in HG002 sheet")
            if not row["vcf"]:
                raise ValueError("A selected HG002 row has no VCF path")
            vcf = (sheet.parent / row["vcf"]).resolve(strict=True)
            check_sample(vcf, sample)
            tech = row.get("technology") or ""
            queries.append((sample, label, vcf, row.get("sex") or "0", tech, caller, settings))
            root = bench / "settings" / settings if settings else bench
            decisions = root / "callsets" / caller / label / "benchmark"
            if reuse_benchmark and not row.get("caller") and not decisions.is_dir():
                decisions = root / "samples" / label / "benchmark"
            if reuse_benchmark and not all((decisions / f).is_file() for f in ("summary.json", "tp-comp.vcf.gz", "fp.vcf.gz")):
                raise ValueError(f"Missing primary Truvari decisions for HG002 callset {label} in {decisions}")
            for model in ("lund", "stockholm"):
                ranked = annot / "samples" / label / "models" / model / "ranked.tsv"
                if reuse_annot and not (ranked.is_file() and ranked.with_name("ranking.json").is_file()):
                    raise ValueError(f"Missing paired {model} export for HG002 callset {label} in {annot}")
                ranks.append((label, tech, caller, settings, vcf, decisions, model, ranked))
    if not seen or labels - seen:
        raise ValueError("No matching HG002/NA24385 row for one or more requested labels")
    outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=outdir) as tmp:
        scratch = Path(tmp)
        for name, columns, rows in (
                ("queries.csv", ("sample", "label", "vcf", "sex", "technology", "caller", "settings"), queries),
                ("ranks.csv", ("callset", "technology", "caller", "settings", "query_vcf", "benchmark", "model", "ranked_tsv"), ranks)):
            with (scratch / name).open("w", newline="") as dst:
                writer = csv.writer(dst, lineterminator="\n")
                writer.writerow(columns)
                writer.writerows(rows)
        for path in scratch.iterdir():
            path.replace(outdir / path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--annot", type=Path, required=True, help="Paired sv-annotate output root")
    parser.add_argument("--benchmark", type=Path, required=True, help="sv-benchmark output root")
    parser.add_argument("--reuse-benchmark", action="store_true", help="Locate and verify existing primary decision files")
    parser.add_argument("--reuse-annot", action="store_true", help="Verify existing paired rank exports")
    parser.add_argument("--label", action="append", default=[], help="Select an exact HG002 callset label (repeatable)")
    args = parser.parse_args()
    try:
        prepare(args.input, args.outdir, args.annot.resolve(), args.benchmark.resolve(), set(args.label),
                args.reuse_benchmark, args.reuse_annot)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))
