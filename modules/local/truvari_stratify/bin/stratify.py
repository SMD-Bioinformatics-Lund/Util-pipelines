#!/usr/bin/env python3
"""Summarize existing Truvari match decisions by type and size."""

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import sys

import truvari


OUTCOMES = ("TP-base", "TP-comp", "FP", "FN")
SIZE_ORDER = {label: index for index, label in enumerate(["ALL", *truvari.SZBINS])}
COLUMNS = ("label", "sample", "caller", "technology", "stage", "svtype", "size_bin",
           *OUTCOMES, "precision", "recall", "f1")


def bench_decisions(directory):
    for outcome in OUTCOMES:
        with truvari.VariantFile(directory / f"{outcome.lower()}.vcf.gz") as variants:
            for record in variants:
                yield outcome, record


def refined_decisions(directory):
    # Refine's final GA4GH files include the updated decisions and all unrefined regions.
    for side, unmatched in (("base", "FN"), ("comp", "FP")):
        path = directory / f"refine.{side}.vcf.gz"
        decisions = {"TP": f"TP-{side}", unmatched: unmatched}
        with truvari.VariantFile(path) as variants:
            for record in variants:
                yield decisions[record.samples[0]["BD"]], record


def strata(records, summary_path):
    summary = json.loads(summary_path.read_text())
    totals = Counter()
    groups = defaultdict(Counter)
    for outcome, record in records:
        kind = record.var_type().name
        size = truvari.get_sizebin(record.var_size())
        totals[outcome] += 1
        for key in ((kind, "ALL"), ("ALL", size), (kind, size)):
            groups[key][outcome] += 1

    if any(totals[outcome] != summary[outcome] for outcome in OUTCOMES):
        raise ValueError(f"Match VCF counts do not agree with {summary_path}")

    for kind, size in sorted(groups, key=lambda group: (group[0], SIZE_ORDER[group[1]])):
        counts = groups[kind, size]
        tp_base, tp_comp, fp, fn = (counts[outcome] for outcome in OUTCOMES)
        precision = tp_comp / (tp_comp + fp) if tp_comp + fp else None
        recall = tp_base / (tp_base + fn) if tp_base + fn else None
        _, _, f1 = truvari.performance_metrics(tp_base, tp_comp, fn, fp)
        yield kind, size, tp_base, tp_comp, fp, fn, precision, recall, f1


def write_report(callsets, stream):
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    for callset in callsets:
        directory = Path(callset["benchmark"])
        identity = [callset[key] for key in COLUMNS[:4]]
        stages = [("bench", bench_decisions(directory), directory / "summary.json")]
        refined = directory / "refine.variant_summary.json"
        if refined.is_file():
            stages.append(("refine", refined_decisions(directory), refined))
        for stage, records, summary in stages:
            for row in strata(records, summary):
                writer.writerow([*identity, stage, *row])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="JSON list of callsets and benchmark directories")
    args = parser.parse_args()
    write_report(json.loads(args.manifest.read_text()), sys.stdout)
