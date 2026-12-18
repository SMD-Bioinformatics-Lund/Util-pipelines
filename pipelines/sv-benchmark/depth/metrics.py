"""Recount the four unrefined Truvari decision VCFs from util_pipelines."""

import csv
import gzip
import json
import re
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict


OUTCOMES = ("TP-base", "TP-comp", "FP", "FN")
SLIDE_BINS = (50, 300, 400, 1000, 5000)
MIN_BP, MAX_BP = 50, 50000
CALLERS = {"sawfish": "Sawfish", "sniffles2": "Sniffles2", "manta": "Manta",
           "tiddit": "TIDDIT", "gatk": "GATK"}
MERGES = {"svdb": "SVDB", "truvari": "Truvari collapse"}
ALLELE = re.compile(rb"[ACGTNacgtn]+")
CONTIG = b"##contig=<ID="


def read_bed(path):
    """Index the union of a named BED track. BED coordinates are half-open."""
    intervals = defaultdict(list)
    with path.open("rb") as probe:
        opener = gzip.open if probe.read(2) == b"\x1f\x8b" else open
    with opener(path, "rt") as source:
        for number, line in enumerate(source, 1):
            line = line.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            try:
                chrom, start, end = line.split()[:3]
                start, end = int(start), int(end)
                if not 0 <= start < end:
                    raise ValueError
            except ValueError as exc:
                raise ValueError(f"{path}:{number} has an invalid BED interval") from exc
            intervals[chrom].append((start, end))
    if not intervals:
        raise ValueError(f"No intervals in {path}")
    index = {}
    for chrom, spans in intervals.items():
        starts, ends = [], []
        for start, end in sorted(spans):
            if ends and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
        index[chrom] = starts, ends
    return index


def overlaps(index, chrom, start, end):
    if chrom not in index:
        return False
    starts, ends = index[chrom]
    i = bisect_left(starts, end) - 1
    return i >= 0 and ends[i] > start


def decisions(directory, bins, tracks):
    # Assign base and comparison decisions independently, as in TRUVARI_STRATIFY.
    counts = defaultdict(Counter)
    contigs = set()
    for outcome in OUTCOMES:
        path = directory / (outcome.lower() + ".vcf.gz")
        with gzip.open(path, "rb") as vcf:
            for line in vcf:
                if line.startswith(b"#"):
                    if tracks and line.startswith(CONTIG):
                        contigs.add(line[len(CONTIG):].split(b",", 1)[0].split(b">", 1)[0].decode())
                    continue
                chrom, pos, _, ref, alt, _ = line.split(b"\t", 5)
                size = abs(len(ref) - len(alt))
                if not (MIN_BP <= size <= MAX_BP and ALLELE.fullmatch(ref) and ALLELE.fullmatch(alt)):
                    raise ValueError(f"Unexpected allele in {path}. Expected resolved 50–50000 bp DEL/INS")
                kind = "DEL" if len(ref) > len(alt) else "INS"
                groups = [("ALL", "ALL")]
                if tracks:
                    chrom = chrom.decode()
                    start = int(pos) - 1
                    end = start + (1 if kind == "INS" else len(ref))
                    for name, index in tracks.items():
                        hit = overlaps(index, chrom, start, end)
                        groups.append((name, "inside" if hit else "outside"))
                lengths = (None, bisect_right(bins, size) - 1) if bins else (None,)
                for group in groups:
                    for length in lengths:
                        counts[group, "ALL", length][outcome] += 1
                        counts[group, kind, length][outcome] += 1

    for name, index in tracks.items():
        if not contigs.intersection(index):
            raise ValueError(f"BED {name} has no contigs in common with the decision VCF headers")
    summary = json.loads((directory / "summary.json").read_text())
    totals = counts[("ALL", "ALL"), "ALL", None]
    if any(totals[key] != summary[key] for key in OUTCOMES):
        raise ValueError(f"Decision counts disagree with {directory / 'summary.json'}")
    return counts


def rates(counts):
    tp_base, tp_comp, fp, fn = (counts[k] for k in OUTCOMES)
    query, truth = tp_comp + fp, tp_base + fn
    precision = tp_comp / query if query else None
    recall = tp_base / truth if truth else None
    f1 = None
    if query and truth:
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0
    return dict(query=query, truth=truth, **{k: counts[k] for k in OUTCOMES},
                precision=precision, recall=recall, f1=f1)


def reports(run, outdir, bins, tracks):
    """Write the two notebook tables and a separate table of region contrasts."""
    with (run / "callsets.csv").open() as stream:
        callsets = list(csv.DictReader(stream))
    if not callsets:
        raise ValueError("Empty callset manifest")
    groups = [("ALL", "ALL")] + [(name, side) for name in tracks for side in ("inside", "outside")]
    ranges = [(None, MIN_BP, MAX_BP)]
    for i, lo in enumerate(bins):
        hi = bins[i + 1] - 1 if i + 1 < len(bins) else MAX_BP
        ranges.append((i, lo, hi))

    tables = defaultdict(list)
    for entry in callsets:
        caller = entry["caller"]
        directory = run / "benchmark" / "callsets" / caller / entry["label"] / "benchmark"
        counts = decisions(directory, bins, tracks)
        # Early wrapper manifests only recorded technology.
        library = entry.get("library") or ("HiFi" if entry["technology"] == "hifi" else "Short reads")
        meta = dict(series="depth", library=library,
                    depth_x=entry["depth_x"], callers=" + ".join(CALLERS[c] for c in entry["sources"].split(",")),
                    method=MERGES.get(caller, "Single"))
        for group in groups:
            for i, lo, hi in ranges:
                table = "metrics" if i is None else "length_groups"
                extra = {}
                if group[0] != "ALL":
                    table = "regions"
                    extra = dict(region=group[0], overlap=group[1],
                                 length_bp="ALL" if i is None else f"{lo}-{hi}")
                for kind in ("ALL", "DEL", "INS"):
                    row = dict(meta, svtype=kind, min_bp=lo, max_bp=hi, **rates(counts[group, kind, i]))
                    row.update({field: entry[field] for field in ("technology", "label", "caller",
                                                                 "achieved_depth_x", "seed")})
                    tables[table].append(dict(row, **extra))

    for name, rows in tables.items():
        path = outdir / (name + ".tsv")
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote {len(rows)} rows to {path}")
