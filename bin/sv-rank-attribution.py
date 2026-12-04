#!/usr/bin/env python3
"""Report paired clinical SV ranks or GIAB category effects from completed rank exports."""

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import json
from itertools import groupby
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory


MODELS = ("lund", "stockholm")


def read_table(path, required, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        if not set(required) <= set(reader.fieldnames or ()):
            raise ValueError(f"{path} requires {', '.join(required)}")
        return list(reader), reader.fieldnames


def read_ledger(path):
    rows, _ = read_table(path, ("callset", "event_id", "priority", "stage", "allele_ids"))
    events = defaultdict(dict)
    identities = {}
    for row in rows:
        case, event = row["callset"], row["event_id"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,254}", case or ""):
            raise ValueError("Use the callset label from the annotation samplesheet")
        if not event or event in events[case] or not row["stage"] or row["priority"] not in ("primary", "secondary"):
            raise ValueError("Supply unique (callset,event_id), a stage, and primary or secondary priority")
        if row["stage"] == "pending":
            raise ValueError("Finish adjudicating pending events in the target ledger before reporting")
        digest = row.get("query_sha256")
        if digest and identities.setdefault(case, digest) != digest:
            raise ValueError("A callset has inconsistent frozen query hashes in the target ledger")
        ids = row["allele_ids"].split("|") if row["allele_ids"] else []
        if (row["stage"] == "ranked" and not ids) or "" in ids or len(ids) != len(set(ids)):
            raise ValueError("Ranked events require one or more distinct effective allele IDs")
        events[case][event] = (row["priority"], row["stage"], ids)
    if not events:
        raise ValueError("The target ledger is empty")
    return events, identities


def read_model(directory, model, query_sha):
    folder = directory / "models" / model
    meta = json.loads((folder / "ranking.json").read_text())
    if meta["query_sha256"] != query_sha or meta["model"] != model:
        raise ValueError(f"Query or model mismatch in {folder}")
    rows, header = read_table(folder / "ranked.tsv", ("id", "rank_score"), "\t")
    categories = [k.removeprefix("category:") for k in header if k.startswith("category:")]
    if not categories:
        raise ValueError(f"No named components in {folder}")
    alleles = {}
    for row in rows:
        allele = row["id"]
        score = float(row["rank_score"])
        parts = {k: float(row["category:" + k]) for k in categories}
        if (not allele or allele in alleles or not math.isfinite(score)
                or not math.isclose(score, math.fsum(parts.values()), rel_tol=0, abs_tol=1e-6)):
            raise ValueError(f"ID or component check failed in {folder}")
        alleles[allele] = score, parts
    if len(alleles) != meta["scored_records"]:
        raise ValueError(f"Ranked row count mismatch in {folder}")
    return alleles, categories, meta["effective_model_sha256"]


def tie_intervals(scores):
    positions = {}
    higher = 0
    for score, count in sorted(Counter(scores.values()).items(), reverse=True):
        positions[score] = (higher + 1, higher + count)
        higher += count
    return positions


def completion(scores, intervals, ids, k):
    weakest = min(scores[i] for i in ids)
    first, last = intervals[weakest]
    first += sum(scores[i] == weakest for i in ids) - 1
    status = "definite" if last <= k else ("tie_crosses_cutoff" if first <= k else "outside")
    return first, last, status


def add_rule_coverage(directory, model, records, coverage):
    path = directory / "models" / model / "rank_coverage.tsv"
    if not path.is_file():
        return
    fields = ("category", "status", "rule", "field", "not_reported_score", "with_value", "missing_value")
    rows, _ = read_table(path, fields, "\t")
    for row in rows:
        if row["status"] != "enabled":
            continue
        present, missing = int(row["with_value"]), int(row["missing_value"])
        if min(present, missing) < 0 or present + missing != records:
            raise ValueError(f"Rule coverage and ranked allele count disagree in {path}")
        key = (model, row["category"], row["rule"], row["field"], row["not_reported_score"])
        coverage[key].update(callsets=1, with_value=present, missing_value=missing)


def report(annot, ledger, outdir, k):
    events, identities = read_ledger(ledger)
    index, _ = read_table(annot / "rankings.csv", ("label", "model"))
    entries = Counter((r["label"], r["model"]) for r in index)
    model_digests = {m: json.loads((annot / "rank_models" / m / "model.json").read_text())["effective_sha256"]
                     for m in MODELS}
    outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=outdir) as tmp:
        scratch = Path(tmp)
        with ExitStack() as stack:
            def table(name, fields):
                writer = csv.writer(stack.enter_context((scratch / name).open("w", newline="")), delimiter="\t", lineterminator="\n")
                writer.writerow(fields.split())
                return writer

            target = table("target_ranks.tsv", "callset event_id priority stage model drop_category ranked_background allele_ids first_complete last_complete top_k status")
            parts = table("target_alleles.tsv", "callset event_id model id rank_score rank_min rank_max category_scores")
            profile = table("category_profile.tsv", "callset model effective_model_sha256 category n nonzero distinct min max")
            paired = table("paired_targets.tsv", "callset event_id priority stage top_k lund_first lund_last lund_status stockholm_first stockholm_last stockholm_status")
            retrieval = table("clinical_retrieval.tsv", "priority model drop_category top_k intended ranked definite possible_including_ties tie_crosses_cutoff outside unranked callsets_with_definite")
            concordance = table("paired_retrieval.tsv", "priority top_k lund_status stockholm_status events")
            attrition = table("attrition.tsv", "priority stage events")
            rules = table("rule_coverage.tsv", "model category rule field not_reported_score callsets_with_rule study_callsets with_value missing_value")
            coverage = defaultdict(Counter)
            paired_counts = Counter()
            stages = Counter()
            totals = defaultdict(Counter)
            hit_callsets = defaultdict(set)
            for case, targets in events.items():
                directory = annot / "samples" / case
                query_sha = json.loads((directory / "query_identity.json").read_text())["sha256"]
                if case in identities and identities[case] != query_sha:
                    raise ValueError("Target lookup and ranking used different frozen query VCFs")
                reference_ids = None
                baseline = defaultdict(list)
                for model in MODELS:
                    if entries[case, model] != 1:
                        raise ValueError(f"Expected one {model} output per listed callset")
                    alleles, categories, model_sha = read_model(directory, model, query_sha)
                    if model_sha != model_digests[model]:
                        raise ValueError(f"Ranked scores and published {model} configuration disagree")
                    add_rule_coverage(directory, model, len(alleles), coverage)
                    if reference_ids is not None and reference_ids != alleles.keys():
                        raise ValueError("The presets scored different allele sets within one callset")
                    reference_ids = set(alleles)
                    for cat in categories:
                        values = [p[cat] for _, p in alleles.values()]
                        profile.writerow((case, model, model_sha, cat, len(values), sum(v != 0 for v in values),
                                          len(set(values)), min(values, default=""), max(values, default="")))
                    for drop in (None, *categories):
                        scores = {a: (s - p[drop] if drop else s) for a, (s, p) in alleles.items()}
                        intervals = tie_intervals(scores)
                        for event, (priority, stage, ids) in targets.items():
                            outcome = ("", "", "unranked")
                            if stage == "ranked":
                                if not all(i in scores for i in ids):
                                    raise ValueError("A ranked event has an unmatched effective ID. Recheck the ledger.")
                                outcome = completion(scores, intervals, ids, k)
                                if drop is None:
                                    for i in ids:
                                        parts.writerow((case, event, model, i, scores[i], *intervals[scores[i]],
                                                        json.dumps(alleles[i][1], separators=(",", ":"))))
                            if drop is None:
                                baseline[event].extend(outcome)
                            key = (priority, model, drop or "")
                            totals[key][outcome[2]] += 1
                            if outcome[2] == "definite":
                                hit_callsets[key].add(case)
                            target.writerow((case, event, priority, stage, model, drop or "", len(scores),
                                             "|".join(ids), *outcome[:2], k, outcome[2]))
                for event, (priority, stage, _) in targets.items():
                    pair = baseline[event]
                    paired.writerow((case, event, priority, stage, k, *pair))
                    paired_counts[priority, pair[2], pair[5]] += 1
                    stages[priority, stage] += 1
            for key, counts in sorted(totals.items()):
                intended = sum(counts.values())
                definite, crossing = counts["definite"], counts["tie_crosses_cutoff"]
                retrieval.writerow((*key, k, intended, intended - counts["unranked"], definite, definite + crossing,
                                    crossing, counts["outside"], counts["unranked"], len(hit_callsets[key])))
            for (priority, lund, stockholm), count in sorted(paired_counts.items()):
                concordance.writerow((priority, k, lund, stockholm, count))
            for key, count in sorted(stages.items()):
                attrition.writerow((*key, count))
            for key, counts in sorted(coverage.items()):
                rules.writerow((*key, counts["callsets"], len(events), counts["with_value"], counts["missing_value"]))
        for path in scratch.iterdir():
            path.replace(outdir / path.name)


def giab_effects(source, outdir, k):
    outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=outdir) as tmp:
        output = Path(tmp) / "giab_category_effects.tsv"
        with source.open(newline="") as src, output.open("w", newline="") as dst:
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            fields = ("callset", "technology", "caller", "settings", "model", "effective_model_sha256")
            writer.writerow((*fields, "drop_category", "ranked_background", "top_k", "giab_outcome",
                             "total_query", "scored", "top_k_definite", "top_k_possible"))
            seen = set()
            for key, block in groupby(csv.DictReader(src, delimiter="\t"), key=lambda r: tuple(r[f] for f in fields)):
                if key in seen:
                    raise ValueError("Use the original grouped giab_rank_alleles.tsv from the GIAB report")
                seen.add(key)
                totals, scored, calls = Counter(), Counter(), []
                categories = None
                for row in block:
                    outcome = row["giab_outcome"]
                    totals[outcome] += 1
                    if row["rank_score"] == "":
                        continue
                    score = float(row["rank_score"])
                    parts = json.loads(row["category_scores"])
                    if categories is None:
                        categories = list(parts)
                    if (not parts or set(categories) != parts.keys() or not math.isfinite(score)
                            or not math.isclose(score, math.fsum(parts.values()), rel_tol=0, abs_tol=1e-6)):
                        raise ValueError("Missing or inconsistent named components in GIAB report")
                    scored[outcome] += 1
                    calls.append((score, parts, outcome))
                for drop in (None, *(categories or [])):
                    scores = {i: (s - p[drop] if drop else s) for i, (s, p, _) in enumerate(calls)}
                    intervals = tie_intervals(scores)
                    definite, possible = Counter(), Counter()
                    for i, (_, _, outcome) in enumerate(calls):
                        first, last = intervals[scores[i]]
                        definite[outcome] += last <= k
                        possible[outcome] += first <= k
                    for outcome in ("TP", "FP", "unassessed"):
                        writer.writerow((*key, drop or "", len(calls), k, outcome, totals[outcome], scored[outcome],
                                         definite[outcome], possible[outcome]))
        output.replace(outdir / output.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--annot", type=Path, help="Paired sv-annotate output directory")
    mode.add_argument("--giab-alleles", type=Path, help="giab_rank_alleles.tsv from the native GIAB report")
    parser.add_argument("--targets", type=Path, help="De-identified target ledger CSV for --annot")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--top-k", type=int, default=50)
    args = parser.parse_args()
    if args.top_k < 1:
        parser.error("--top-k must be positive")
    if bool(args.annot) != bool(args.targets):
        parser.error("--annot and --targets must be supplied together")
    try:
        if args.annot:
            report(args.annot, args.targets, args.outdir, args.top_k)
        else:
            giab_effects(args.giab_alleles, args.outdir, args.top_k)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
