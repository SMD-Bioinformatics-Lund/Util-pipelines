#!/usr/bin/env python3
"""List frozen query alleles overlapping clinical review windows, without reading rank scores."""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "modules/local/query_ids/bin"))
from query_ids import normalized_lines


def read_windows(path):
    events = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        if not {"callset", "event_id", "priority", "chrom", "start", "end"} <= set(rows.fieldnames or ()):
            raise ValueError("Windows CSV needs callset,event_id,priority,chrom,start,end")
        for row in rows:
            case, event, priority = row["callset"], row["event_id"], row["priority"]
            start, end = int(row["start"]), int(row["end"])
            if not (case and event and row["chrom"] and 1 <= start <= end and priority in ("primary", "secondary")):
                raise ValueError(f"Invalid event, priority or inclusive window on windows CSV line {rows.line_num}")
            previous, windows = events[case].setdefault(event, (priority, []))
            if priority != previous:
                raise ValueError("All windows for an event must have the same priority")
            windows.append((row["chrom"], start, end))
    if not events:
        raise ValueError("The windows CSV has no events")
    return events


def query_files(sheet, cases):
    paths = {}
    with sheet.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        if not {"sample", "vcf"} <= set(rows.fieldnames or ()):
            raise ValueError("Supply the frozen merged samplesheet with sample and vcf columns")
        for row in rows:
            case = row.get("label") or row["sample"]
            if case in cases:
                if case in paths or not row["vcf"]:
                    raise ValueError("Expected one frozen query VCF per target callset label")
                paths[case] = (row["sample"], sheet.parent / row["vcf"])
    if paths.keys() != cases.keys():
        raise ValueError("A target callset label is missing from the frozen samplesheet")
    return paths


def scan_query(path, sample, case, events, writer):
    by_chrom = defaultdict(list)
    for event, (_, windows) in events.items():
        for chrom, start, end in windows:
            by_chrom[chrom].append((start, end, event))
    counts = Counter()
    declared = set()
    digest = hashlib.sha256()
    checked_sample = False
    for line, identity in normalized_lines(path):
        digest.update(line.encode("utf-8"))
        if identity is None:
            if line.startswith("##contig=<ID="):
                declared.add(re.split("[,>]", line[len("##contig=<ID="):], maxsplit=1)[0])
            if line.startswith("#CHROM\t"):
                if line.rstrip("\r\n").split("\t")[9:] != [sample]:
                    raise ValueError("The frozen VCF header must have exactly the sample declared in its sheet")
                checked_sample = True
            continue
        chrom, pos, allele, ref, alt, _, filt, info = line.rstrip("\r\n").split("\t")[:8]
        fields = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
        pos = int(pos)
        symbolic = alt.startswith("<") and alt.endswith(">")
        mate = re.search(r"[\[\]]([^\[\]]+):(\d+)[\[\]]", alt)
        kind = fields.get("SVTYPE", "")
        if not kind:
            if mate or (alt != "." and (alt.startswith(".") or alt.endswith("."))):
                kind = "BND"
            elif symbolic:
                kind = alt[1:-1].split(":")[0]
            elif len(ref) != len(alt):
                kind = "DEL" if len(ref) > len(alt) else "INS"
        base_kind = kind.split(":", 1)[0]
        end = fields.get("END", "")
        length = fields.get("SVLEN", "")
        if not length and not symbolic and base_kind in ("DEL", "INS"):
            length = str(len(alt) - len(ref))
        stop = pos + len(ref) - 1
        if base_kind in ("INS", "BND", "TRA") or mate:
            stop = pos
        elif end.isdecimal():
            stop = max(pos, int(end))
        elif symbolic and length.lstrip("-").isdecimal() and base_kind in ("DEL", "DUP", "INV", "CNV"):
            stop = pos + abs(int(length))
        hits = {event for lo, hi, event in by_chrom.get(chrom, ()) if lo <= stop and pos <= hi}
        mate_chrom, mate_pos = "", ""
        if mate:
            mate_chrom, mate_pos = mate.groups()
        elif base_kind in ("BND", "TRA") and fields.get("CHR2"):
            mate_chrom = fields["CHR2"]
            mate_pos = fields.get("POS2", end)
        if mate_chrom and mate_pos.isdecimal():
            hits.update(event for lo, hi, event in by_chrom.get(mate_chrom, ()) if lo <= int(mate_pos) <= hi)
        for event in sorted(hits):
            counts[event] += 1
            writer.writerow((case, event, allele, identity[0], identity[1], chrom, pos, stop, kind, length,
                             mate_chrom, mate_pos, alt if symbolic or mate or kind == "BND" else "literal",
                             filt, fields.get("CIPOS", ""), fields.get("CIEND", "")))
    if not checked_sample:
        raise ValueError("A frozen query VCF lacks the expected sample header")
    absent_contigs = by_chrom.keys() - declared if declared else set()
    return digest.hexdigest(), counts, absent_contigs


def run(sheet, windows, outdir):
    events = read_windows(windows)
    paths = query_files(sheet, events)
    outdir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=outdir) as tmp:
        scratch = Path(tmp)
        with ((scratch / "candidates.tsv").open("w", newline="") as candidates,
              (scratch / "review-template.csv").open("w", newline="") as template):
            found = csv.writer(candidates, delimiter="\t", lineterminator="\n")
            found.writerow(("callset", "event_id", "id", "input_record", "original_id", "chrom", "pos", "span_end",
                            "svtype", "svlen", "mate_chrom", "mate_pos", "alt", "filter", "cipos", "ciend"))
            ledger = csv.writer(template, lineterminator="\n")
            ledger.writerow(("callset", "event_id", "priority", "stage", "allele_ids", "query_sha256",
                             "candidate_count", "window_contigs_absent_from_header"))
            for case, targets in events.items():
                sample, path = paths[case]
                digest, counts, absent = scan_query(path, sample, case, targets, found)
                for event, (priority, ranges) in targets.items():
                    missing = sorted({chrom for chrom, _, _ in ranges} & absent)
                    ledger.writerow((case, event, priority, "pending", "", digest, counts[event], "|".join(missing)))
        for path in scratch.iterdir():
            path.replace(outdir / path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calls", type=Path, required=True)
    parser.add_argument("--windows", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    try:
        run(args.calls, args.windows, args.outdir)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))
