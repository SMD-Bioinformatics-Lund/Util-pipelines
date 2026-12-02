#!/usr/bin/env python3
"""Prepare eligible SVs, run Truvari, and export native benchmark metrics."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess

from intervaltree import IntervalTree
import pysam


MIN_SIZE, MAX_SIZE = 50, 50_000
BASES = re.compile(r"[ACGTN]+", re.IGNORECASE)
COUNTS = ("TP-base", "TP-comp", "FP", "FN")


def read_bed(path, lengths):
    rows = defaultdict(list)
    with path.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rt") as bed:
        for line_number, line in enumerate(bed, 1):
            line = line.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            try:
                chrom, start, end = line.split()[:3]
                start, end = int(start), int(end)
                if not 0 <= start < end <= lengths[chrom]:
                    raise ValueError
            except (ValueError, KeyError) as error:
                raise ValueError(f"{path}:{line_number}: invalid BED interval for the supplied reference") from error
            rows[chrom].append((start, end))
    return {chrom: union(intervals) for chrom, intervals in rows.items()}


def union(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def intersection(left, right):
    i = j = 0
    while i < len(left) and j < len(right):
        start = max(left[i][0], right[j][0])
        end = min(left[i][1], right[j][1])
        if start < end:
            yield start, end
        if left[i][1] <= right[j][1]:
            i += 1
        else:
            j += 1


def effective_regions(confident, assay, lengths):
    regions = read_bed(confident, lengths)
    if assay:
        assayed = read_bed(assay, lengths)
        regions = {chrom: list(intersection(ranges, assayed.get(chrom, [])))
                   for chrom, ranges in regions.items()}
    regions = {chrom: intervals for chrom, intervals in regions.items() if intervals}
    if not regions:
        raise ValueError("No benchmark territory remains after applying the BED inputs")
    with Path("effective.bed").open("w") as bed:
        for chrom in lengths:
            for start, end in regions.get(chrom, []):
                bed.write(f"{chrom}\t{start}\t{end}\n")
    return {chrom: IntervalTree.from_tuples(intervals) for chrom, intervals in regions.items()}


def eligibility(record, sample, scope, reference):
    if len(record.alts or ()) != 1:
        return "non_biallelic"
    if not any(a == 1 for a in record.samples[sample].get("GT", ()) or ()):
        return "no_alt_genotype"
    if set(record.filter) - {"PASS"}:
        return "filtered"
    alt = record.alts[0]
    symbolic_del = alt == "<DEL>"
    end = record.stop if symbolic_del else record.start + len(record.ref)
    if symbolic_del and (end <= record.pos or len(record.ref) != 1):
        return "invalid_symbolic_deletion"
    tree = scope.get(record.contig)
    if tree is None or not any(end <= interval.end for interval in tree.at(record.start)):
        return "outside_regions"
    if not BASES.fullmatch(record.ref) or (not symbolic_del and not BASES.fullmatch(alt)):
        return "unsupported_allele"
    anchor_end = record.start + len(record.ref)
    if (not symbolic_del or record.ref.upper() != "N") and (
        reference.fetch(record.contig, record.start, anchor_end).upper() != record.ref.upper()
    ):
        raise ValueError(f"VCF REF does not match the FASTA at {record.contig}:{record.pos}")

    size = end - record.pos if symbolic_del else abs(len(record.ref) - len(alt))
    if size < MIN_SIZE:
        return "small_variant_context"
    if size > MAX_SIZE:
        return "over_max_size"
    kind = "DEL" if symbolic_del or len(record.ref) > len(alt) else "INS"
    if "SVTYPE" in record.info and record.info["SVTYPE"] != kind:
        return "unsupported_type"
    return "eligible"


def prepare(path, destination, sample, scope, reference, refine):
    counts = Counter()
    resolved_deletions = 0
    with pysam.VariantFile(path) as source:
        names = list(source.header.samples)
        if len(names) != 1 or (sample is not None and names[0] != sample):
            raise ValueError(f"{path} must contain exactly one sample matching the CSV when supplied")
        if "GT" not in source.header.formats:
            raise ValueError(f"{path} must declare FORMAT/GT")
        sample = names[0]
        lengths = dict(zip(reference.references, reference.lengths))
        shared = set(lengths).intersection(source.header.contigs)
        if source.header.contigs and not shared:
            raise ValueError(f"{path} has no contigs in common with the supplied FASTA")
        header = source.header.copy()
        if "SVLEN" not in header.info:
            header.info.add("SVLEN", 1, "Integer", "Length difference of the literal benchmark allele")
        elif header.info["SVLEN"].type != "Integer" or header.info["SVLEN"].number not in (1, ".", "A"):
            raise ValueError(f"{path} must declare SVLEN as an Integer with Number 1, . or A")
        for chrom in scope:
            if chrom not in header.contigs:
                header.contigs.add(chrom, length=lengths[chrom])
            elif header.contigs[chrom].length not in (None, lengths[chrom]):
                raise ValueError(f"{path} and FASTA disagree on contig length for {chrom}")
        with pysam.VariantFile(destination, "wz", header=header) as output:
            for record in source:
                state = eligibility(record, sample, scope, reference)
                counts[state] += 1
                if state == "eligible" or (refine and state == "small_variant_context"):
                    record.translate(header)
                    if record.alts == ("<DEL>",):
                        # POS is the anchor; END is the last deleted base in VCF coordinates.
                        ref = reference.fetch(record.contig, record.start, record.stop).upper()
                        record.alleles = (ref, ref[0])
                        resolved_deletions += 1
                    record.info["SVLEN"] = len(record.alts[0]) - len(record.ref)
                    record.stop = record.start + len(record.ref)
                    output.write(record)
    pysam.tabix_index(destination, preset="vcf", force=True)
    return sample, dict(counts), resolved_deletions


def benchmark(args):
    with pysam.FastaFile("reference.fa") as reference:
        lengths = dict(zip(reference.references, reference.lengths))
        scope = effective_regions(args.confident, args.regions, lengths)
        truth_sample, truth_counts, truth_resolved = prepare(
            "truth.vcf", "truth.vcf.gz", None, scope, reference, args.refine
        )
        _, query_counts, query_resolved = prepare(
            "query.vcf", "query.vcf.gz", args.sample, scope, reference, args.refine
        )

    subprocess.run(
        ["truvari", "bench", "--base", "truth.vcf.gz", "--comp", "query.vcf.gz",
         "--reference", "reference.fa", "--includebed", "effective.bed", "--output", "benchmark",
         "--bSample", truth_sample, "--cSample", args.sample, "--passonly", "--no-ref", "a",
         "--sizemin", str(MIN_SIZE), "--sizefilt", str(MIN_SIZE), "--sizemax", str(MAX_SIZE),
         "--refdist", "2000", "--chunksize", "5000", "--pctseq", "0.7", "--pctsize", "0.7",
         "--pick", "ac", "--bnddist", "-1", "--no-decompose"],
        check=True,
    )
    bench = Path("benchmark")
    summaries = {"bench": bench / "summary.json"}
    refine_status = "not_requested"
    if args.refine:
        refine_status = "no_candidate_regions"
        if (bench / "candidate.refine.bed").read_text().strip():
            subprocess.run(
                ["truvari", "refine", str(bench), "--align", "poa",
                 "--use-original-vcfs", "--threads", str(args.threads)],
                check=True,
            )
            refined = bench / "refine.variant_summary.json"
            refine_log = bench / "refine.log.txt"
            if refined.is_file():
                summaries["refine"] = refined
                refine_status = "completed"
            elif refine_log.is_file() and "No regions to be refined" in refine_log.read_text():
                refine_status = "no_refinable_regions"
            else:
                raise ValueError("Truvari refine finished without its variant summary")
    Path("assessment.json").write_text(json.dumps({
        "truth_sample": truth_sample,
        "truth_records": truth_counts,
        "query_records": query_counts,
        "symbolic_deletions_resolved": {"truth": truth_resolved, "query": query_resolved},
        "refinement": refine_status,
    }, indent=2) + "\n")
    with Path("metrics.rows.tsv").open("w") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        for stage, path in summaries.items():
            stats = json.loads(path.read_text())
            tp_base, tp_comp, fp, fn = (stats[key] for key in COUNTS)
            # Truvari leaves both ratios null if either input has no eligible calls.
            precision = tp_comp / (tp_comp + fp) if tp_comp + fp else None
            recall = tp_base / (tp_base + fn) if tp_base + fn else None
            writer.writerow([args.label, args.sample, stage, tp_base, tp_comp, fp, fn, precision, recall, stats["f1"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--label", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--confident", required=True, type=Path)
    parser.add_argument("--regions", type=Path)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--threads", type=int, default=1)
    benchmark(parser.parse_args())
