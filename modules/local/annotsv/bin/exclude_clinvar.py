#!/usr/bin/env python3
"""Copy a GRCh38 AnnotSV database, excluding direct ClinVar and optionally dbVar rows."""

import argparse
import json
import os
from pathlib import Path
import re
import shutil


# AnnotSV 3.4.4 and 3.5.9 store one source per BED row, even for coincident
# intervals. Keep empty BEDs because file presence controls ranking columns.
PATHOGENIC = Path("Annotations_Human/FtIncludedInSV/PathogenicSV/GRCh38")
SMALL = Path("Annotations_Human/FtIncludedInSV/PathogenicSNVindel/GRCh38")
BENIGN = Path("Annotations_Human/SVincludedInFt/BenignSV/GRCh38")
TRACKS = {SMALL / "pathogenic_SNVindel_GRCh38.sorted.bed": (7, 5)}
for kind in ("Loss", "Gain", "Ins", "Inv"):
    TRACKS[PATHOGENIC / f"pathogenic_{kind}_SV_GRCh38.sorted.bed"] = (7, 5)
    TRACKS[BENIGN / f"benign_{kind}_SV_GRCh38.sorted.bed"] = (6, 3)


def filter_bed(source, destination, columns, source_index, exclude_dbvar=False):
    kept = clinvar = dbvar = 0
    with source.open("rb") as bed, destination.open("wb") as output:
        for line_number, line in enumerate(bed, 1):
            if not line.strip() or line.startswith(b"#"):
                output.write(line)
                continue
            row = line.rstrip(b"\r\n").split(b"\t")
            if len(row) != columns or not row[source_index]:
                raise ValueError(f"Unexpected AnnotSV BED layout in {source.name} at row {line_number}")
            origin = row[source_index]
            if re.fullmatch(rb"CLN:[^,;|\s]+", origin):
                clinvar += 1
            elif b"CLN:" in origin or row[-1] == b"CLN":
                raise ValueError(f"Ambiguous ClinVar source in {source.name} at row {line_number}")
            # dbVar imports use a bare label for common SVs or one prefix for
            # a list of accessions. Other sources can also use bare nsv IDs.
            elif exclude_dbvar and re.fullmatch(rb"dbVar(?::[^:\s]+)?", origin, re.I):
                dbvar += 1
            elif exclude_dbvar and b"dbvar" in origin.lower():
                raise ValueError(f"Ambiguous dbVar source in {source.name} at row {line_number}")
            else:
                output.write(line)
                kept += 1
    counts = {"kept": kept, "removed": clinvar + dbvar}
    if exclude_dbvar:
        counts.update(removed_clinvar=clinvar, removed_dbvar=dbvar)
    return counts


def prepare(source, destination, exclude_dbvar=False):
    counts = {}
    for track in TRACKS:
        if ("_Gain_" in track.name or "_Loss_" in track.name) and not (source / track).is_file():
            raise ValueError(f"Expected prepared AnnotSV GRCh38 track {track}")

    def copy_track(src, dest):
        track = Path(src).relative_to(source)
        if track in TRACKS:
            counts[str(track)] = filter_bed(Path(src), Path(dest), *TRACKS[track], exclude_dbvar=exclude_dbvar)
        else:
            # AnnotSV would otherwise import these raw downloads at startup.
            if track.parent in (PATHOGENIC, SMALL, BENIGN):
                if track.match("clinvar*.vcf.gz"):
                    return
                if exclude_dbvar and (track.match("GRCh38.nr_*.pathogenic.tsv.gz") or
                                      track.match("GRCh38.nr_*.common.bed.gz")):
                    return
            shutil.copyfile(src, dest)

    # AnnotSV can update its databases. Never share writable links with the
    # reference or other runs. Coordinate-to-gene lookup tables remain valid.
    shutil.copytree(source, destination, copy_function=copy_track)
    # copytree preserves directory modes, including those of read-only bundles.
    for folder, _, _ in os.walk(destination):
        os.chmod(folder, 0o700)
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exclude-dbvar", action="store_true")
    args = parser.parse_args()
    counts = prepare(Path("annotations"), Path("filtered"), args.exclude_dbvar)
    suffix = "no_clinvar_dbvar" if args.exclude_dbvar else "no_clinvar"
    Path(f"annotsv.{suffix}.json").write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n")
