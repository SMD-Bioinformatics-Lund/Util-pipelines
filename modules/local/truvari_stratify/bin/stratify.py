#!/usr/bin/env python3
"""Summarize Truvari match decisions by type, size and optional genomic tracks."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import sys

import truvari


OUTCOMES = ("TP-base", "TP-comp", "FP", "FN")
SIZE_ORDER = {label: index for index, label in enumerate(["ALL", *truvari.SZBINS])}
IDENTITY = ("label", "sample", "caller", "technology")
METRICS = (*OUTCOMES, "precision", "recall", "f1")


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


def bed_index(path, lengths):
    with path.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    intervals = defaultdict(list)
    has_records = False
    with opener(path, "rt") as source:
        for line_number, row in enumerate(source, 1):
            row = row.strip()
            if not row or row.startswith(("#", "track ", "browser ")):
                continue
            has_records = True
            try:
                chrom, start, end = row.split()[:3]
                start, end = int(start), int(end)
                if not 0 <= start < end or (chrom in lengths and end > lengths[chrom]):
                    raise ValueError
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: invalid BED interval for the supplied reference") from error
            if chrom in lengths:
                intervals[chrom].append((start, end))
    if has_records and not intervals:
        raise ValueError(f"{path} has no contigs in common with the supplied reference")

    index = {}
    for chrom, spans in intervals.items():
        starts, ends = [], []
        for start, end in sorted(spans):
            if ends and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
        index[chrom] = (starts, ends)
    return index


def overlaps(index, chrom, start, end):
    if chrom not in index:
        return False
    starts, ends = index[chrom]
    offset = bisect_left(starts, end) - 1
    return offset >= 0 and ends[offset] > start


def count_decisions(records, summary_path, tracks):
    summary = json.loads(summary_path.read_text())
    totals = Counter()
    groups = defaultdict(Counter)
    genomic = {name: Counter() for name in tracks}
    for outcome, record in records:
        kind = record.var_type().name
        size = truvari.get_sizebin(record.var_size())
        totals[outcome] += 1
        for key in ((kind, "ALL"), ("ALL", size), (kind, size)):
            groups[key][outcome] += 1
        end = record.start + 1 if kind == "INS" else record.end
        for name, intervals in tracks.items():
            if overlaps(intervals, record.chrom, record.start, end):
                genomic[name][outcome] += 1

    if any(totals[outcome] != summary[outcome] for outcome in OUTCOMES):
        raise ValueError(f"Match VCF counts do not agree with {summary_path}")
    return groups, genomic


def scores(counts):
    tp_base, tp_comp, fp, fn = (counts[outcome] for outcome in OUTCOMES)
    precision = tp_comp / (tp_comp + fp) if tp_comp + fp else None
    recall = tp_base / (tp_base + fn) if tp_base + fn else None
    _, _, f1 = truvari.performance_metrics(tp_base, tp_comp, fn, fp)
    return tp_base, tp_comp, fp, fn, precision, recall, f1


def write_report(callsets, stream, tracks=None, giab_stream=None):
    settings_column = ["settings"] if any(entry.get("settings") for entry in callsets) else []
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow((*IDENTITY, "stage", "svtype", "size_bin", *METRICS, *settings_column))
    giab_writer = None
    if giab_stream is not None:
        giab_writer = csv.writer(giab_stream, delimiter="\t", lineterminator="\n")
        giab_writer.writerow((*IDENTITY, "stage", "stratum", *METRICS, *settings_column))

    for callset in callsets:
        directory = Path(callset["benchmark"])
        identity = [callset[key] for key in IDENTITY]
        settings = [callset.get(key, "") for key in settings_column]
        stages = [("bench", bench_decisions(directory), directory / "summary.json")]
        refined = directory / "refine.variant_summary.json"
        if refined.is_file():
            stages.append(("refine", refined_decisions(directory), refined))
        for stage, records, summary in stages:
            groups, genomic = count_decisions(records, summary, tracks or {})
            for kind, size in sorted(groups, key=lambda group: (group[0], SIZE_ORDER[group[1]])):
                writer.writerow([*identity, stage, kind, size, *scores(groups[kind, size]), *settings])
            if giab_writer:
                for name, counts in genomic.items():
                    giab_writer.writerow([*identity, stage, name, *scores(counts), *settings])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="JSON list of callsets and benchmark directories")
    parser.add_argument("--giab-strata", type=Path, help="JSON list of named genomic BEDs")
    parser.add_argument("--fai", type=Path, help="FASTA index for BED validation")
    args = parser.parse_args()
    callsets = json.loads(args.manifest.read_text())
    if args.giab_strata:
        if not args.fai:
            parser.error("--giab-strata requires --fai")
        lengths = {}
        with args.fai.open() as index:
            for line in index:
                name, length, *_ = line.split()
                lengths[name] = int(length)
        tracks = {
            entry["stratum"]: bed_index(Path(entry["bed"]), lengths)
            for entry in json.loads(args.giab_strata.read_text())
        }
        with Path("metrics_by_giab_stratum.tsv").open("w") as stream:
            write_report(callsets, sys.stdout, tracks, stream)
    else:
        write_report(callsets, sys.stdout)
