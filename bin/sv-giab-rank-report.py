#!/usr/bin/env python3
"""Summarize saved SV rank scores against Truvari query-side decisions."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "modules/local/query_ids/bin"))
from query_ids import normalized_lines, open_vcf


MANIFEST_FIELDS = ("callset", "model", "query_vcf", "benchmark", "ranked_tsv")
GROUP_FIELDS = ("callset", "technology", "caller", "settings")
OUTCOMES = ("TP", "FP", "unassessed")


@dataclass(frozen=True)
class Allele:
    chrom: str
    pos: int
    ref: str
    alt: str
    end: int | None
    kind: str
    size: int | None


def table_rows(path, fields, delimiter):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        if not set(fields).issubset(reader.fieldnames or ()):
            raise ValueError(f"{path} requires columns {', '.join(fields)}")
        yield from reader


def read_query(path):
    calls = {}
    digest = hashlib.sha256()
    for line, identity in normalized_lines(path):
        digest.update(line.encode("utf-8"))
        if identity is None:
            continue
        chrom, pos, identifier, ref, alt, _, _, info = line.rstrip("\r\n").split("\t")[:8]
        fields = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
        end = fields.get("END", "")
        end = int(end) if end.isdecimal() else None
        pos = int(pos)
        size = fields.get("SVLEN", "").lstrip("-")
        size = int(size) if size.isdecimal() else None
        kind = fields.get("SVTYPE")
        if alt.startswith("<") and alt.endswith(">"):
            kind = kind or alt[1:-1].split(":")[0]
            if size is None and end is not None and kind != "INS":
                size = end - pos or None
        elif "[" in alt or "]" in alt or (len(alt) > 1 and "." in alt):
            kind = kind or "BND"
        elif "," not in alt and alt != "." and len(alt) != len(ref):
            kind = kind or ("INS" if len(alt) > len(ref) else "DEL")
            size = size if size is not None else abs(len(ref) - len(alt))
        calls[identifier] = Allele(chrom, pos, ref, alt, end, kind or "unknown", size)
    return calls, digest.hexdigest()


def read_benchmark(directory, calls, sha):
    identity = directory.parent / "query_identity.json"
    has_query_checksum = identity.is_file()
    if has_query_checksum and json.loads(identity.read_text())["sha256"] != sha:
        raise ValueError(f"Benchmark query checksum differs from the frozen VCF for {directory}")
    expected = json.loads((directory / "summary.json").read_text())
    decisions = {}
    for outcome, name in (("TP", "TP-comp"), ("FP", "FP")):
        count = 0
        with open_vcf(directory / (name.lower() + ".vcf.gz")) as vcf:
            for line in vcf:
                if line.startswith("#"):
                    continue
                chrom, pos, identifier, ref, alt, *_ = line.split("\t", 5)
                call = calls.get(identifier)
                if call is None or identifier in decisions or (call.chrom, call.pos) != (chrom, int(pos)):
                    raise ValueError(f"Unexpected or duplicate query ID in benchmark output for {directory}. "
                                     "Use the same frozen VCF and shared ID check for both workflows.")
                literal = (call.ref, call.alt) == (ref, alt)
                prepared_end = call.pos + len(ref) - 1
                size_end = call.pos + call.size if call.size is not None else None
                # HTSlib can extend a symbolic deletion's span using SVLEN during
                # benchmark preparation. Require a verified query for that representation.
                end_matches = (call.end == prepared_end
                               or (has_query_checksum and size_end == prepared_end
                                   and (call.end is None or prepared_end > call.end)))
                resolved = (call.alt == "<DEL>" and len(call.ref) == 1 and len(ref) > 1 and end_matches
                            and alt == ref[0] and call.ref.upper() in ("N", alt))
                if not (literal or resolved):
                    raise ValueError(f"Benchmark alleles disagree with the frozen callset for {directory} "
                                     f"at {chrom}:{pos} in {name.lower()}.vcf.gz "
                                     f"(query type {call.kind}, END {call.end}, size {call.size}, "
                                     f"benchmark REF/ALT lengths {len(ref)}/{len(alt)})")
                decisions[identifier] = outcome
                count += 1
        if count != expected[name]:
            raise ValueError(f"{name} count differs from the Truvari summary for {directory}")
    return decisions


def read_scores(path, calls, sha):
    provenance = path.with_name("ranking.json")
    manifest = json.loads(provenance.read_text()) if provenance.is_file() else {}
    if manifest and manifest["query_sha256"] != sha:
        raise ValueError(f"Ranking query checksum differs from the frozen VCF for {path}")
    scores = {}
    components = {}
    for row in table_rows(path, ("id", "chrom", "pos", "rank_score", "rank_components"), "\t"):
        identifier = row["id"]
        call = calls.get(identifier)
        if call is None or identifier in scores or (call.chrom, call.pos) != (row["chrom"], int(row["pos"])):
            raise ValueError(f"Unexpected or duplicate allele ID in {path}")
        score = float(row["rank_score"])
        if not math.isfinite(score):
            raise ValueError(f"Expected finite scores in {path}")
        scores[identifier] = score
        named = {key.removeprefix("category:"): float(value) for key, value in row.items()
                 if key and key.startswith("category:")}
        components[identifier] = (row["rank_components"], json.dumps(named, separators=(",", ":")) if named else "")
    if manifest and manifest["scored_records"] != len(scores):
        raise ValueError(f"Ranking record count differs from the manifest for {path}")
    return scores, components, manifest.get("effective_model_sha256", "")


def ranks(scores):
    intervals = {}
    higher = 0
    for score, count in sorted(Counter(scores.values()).items(), reverse=True):
        intervals[score] = (higher + 1, higher + count)
        higher += count
    return {identifier: intervals[score] for identifier, score in scores.items()}


def percentile(values, proportion):
    if not values:
        return None
    index = (len(values) - 1) * proportion
    low, high = math.floor(index), math.ceil(index)
    return values[low] + (values[high] - values[low]) * (index - low)


def size_bin(size):
    if size is None:
        return "unknown"
    for limit, label in ((50, "<50"), (100, "50-99"), (500, "100-499"),
                         (1000, "500-999"), (5000, "1000-4999"), (50000, "5000-49999")):
        if size < limit:
            return label
    return ">=50000"


def summarize(writer, prefix, calls, decisions, scores, positions, cutoff):
    groups = defaultdict(list, {("ALL", "ALL"): []})
    for identifier, call in calls.items():
        for group in (("ALL", "ALL"), (call.kind, "ALL"), (call.kind, size_bin(call.size))):
            groups[group].append(identifier)
    for (kind, size), identifiers in groups.items():
        outcomes = defaultdict(list)
        outcomes["ALL"] = identifiers
        for identifier in identifiers:
            outcomes[decisions.get(identifier, "unassessed")].append(identifier)
        for outcome in ("ALL", *OUTCOMES):
            subset = outcomes[outcome]
            scored = [identifier for identifier in subset if identifier in scores]
            values = sorted(scores[identifier] for identifier in scored)
            definite = sum(positions[identifier][1] <= cutoff for identifier in scored)
            possible = sum(positions[identifier][0] <= cutoff for identifier in scored)
            writer.writerow((*prefix, kind, size, outcome, len(subset), len(scored), len(subset) - len(scored),
                             *(percentile(values, q) for q in (0.50, 0.95, 0.99)), cutoff, definite, possible))


def compare(writer, group, models, cutoff):
    for (label_a, scores_a), (label_b, scores_b) in combinations(models.items(), 2):
        common = scores_a.keys() & scores_b.keys()
        positions_a = ranks({identifier: scores_a[identifier] for identifier in common})
        positions_b = ranks({identifier: scores_b[identifier] for identifier in common})
        definite = sum(max(positions_a[i][1], positions_b[i][1]) <= cutoff for i in common)
        possible = sum(max(positions_a[i][0], positions_b[i][0]) <= cutoff for i in common)
        writer.writerow((*group, label_a, label_b, len(common), cutoff, definite, possible))


def report(manifest, directory, cutoff):
    groups = defaultdict(list)
    for row in table_rows(manifest, MANIFEST_FIELDS, ","):
        if any(not row[key] for key in MANIFEST_FIELDS):
            raise ValueError("Fill all required fields in each report manifest row")
        groups[row["callset"]].append(row)
    if not groups:
        raise ValueError("The report manifest has no callsets")

    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".giab-ranks-", dir=directory) as work:
        paths = [Path(work) / name for name in ("giab_rank_alleles.tsv", "giab_rank_summary.tsv",
                                                "giab_rank_comparisons.tsv")]
        with (paths[0].open("w", newline="") as allele_file,
              paths[1].open("w", newline="") as summary_file,
              paths[2].open("w", newline="") as comparison_file):
            alleles, summary, comparisons = [csv.writer(f, delimiter="\t", lineterminator="\n")
                                              for f in (allele_file, summary_file, comparison_file)]
            prefix_fields = (*GROUP_FIELDS, "model", "effective_model_sha256")
            alleles.writerow((*prefix_fields, "id", "chrom", "pos", "svtype", "size", "giab_outcome",
                              "rank_score", "rank_min", "rank_max", "rank_components", "category_scores"))
            summary.writerow((*prefix_fields, "svtype", "size_bin", "giab_outcome", "calls", "ranked", "unranked",
                              "score_p50", "score_p95", "score_p99", "top_k", "top_k_definite", "top_k_possible"))
            comparisons.writerow((*GROUP_FIELDS, "model_a", "model_b", "common_ranked", "top_k",
                                  "shared_definite", "shared_possible"))

            for number, rows in enumerate(groups.values(), 1):
                print(f"Reading benchmark decisions and rankings for callset {number}/{len(groups)} "
                      f"({len(rows)} models).", file=sys.stderr, flush=True)
                first = rows[0]
                group = [first.get(key, "") for key in GROUP_FIELDS]
                shared_fields = (*GROUP_FIELDS, "query_vcf", "benchmark")
                if any(row.get(key) != first.get(key) for row in rows for key in shared_fields):
                    raise ValueError("Use the same query VCF, benchmark and metadata for each callset")
                calls, sha = read_query(manifest.parent / first["query_vcf"])
                decisions = read_benchmark(manifest.parent / first["benchmark"], calls, sha)
                models = {}
                for row in rows:
                    label = row["model"]
                    if label in models:
                        raise ValueError("Each callset and model pair must occur once")
                    scores, parts, model_sha = read_scores(manifest.parent / row["ranked_tsv"], calls, sha)
                    models[label] = scores
                    positions = ranks(scores)
                    prefix = (*group, label, model_sha)
                    for identifier, call in calls.items():
                        alleles.writerow((*prefix, identifier, call.chrom, call.pos, call.kind, call.size,
                                          decisions.get(identifier, "unassessed"), scores.get(identifier),
                                          *positions.get(identifier, ("", "")), *parts.get(identifier, ("", ""))))
                    summarize(summary, prefix, calls, decisions, scores, positions, cutoff)
                compare(comparisons, group, models, cutoff)

        for path in paths:
            path.replace(directory / path.name)
    print(f"Wrote {len(paths)} GIAB rank tables to {directory}.", file=sys.stderr, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="CSV of callsets, benchmarks and rankings")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--top-k", type=int, default=50)
    args = parser.parse_args()
    if args.top_k < 1:
        parser.error("--top-k must be positive")
    try:
        report(args.input, args.outdir, args.top_k)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
