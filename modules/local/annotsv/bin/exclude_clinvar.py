#!/usr/bin/env python3
"""Prepare one private GRCh38 AnnotSV database without direct ClinVar records."""

import json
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


def filter_bed(source, destination, columns, source_index):
    kept = removed = 0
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
                removed += 1
            elif b"CLN:" in origin or row[-1] == b"CLN":
                raise ValueError(f"Ambiguous ClinVar source in {source.name} at row {line_number}")
            else:
                output.write(line)
                kept += 1
    return {"kept": kept, "removed": removed}


def prepare(source, destination):
    counts = {}
    for track in TRACKS:
        if ("_Gain_" in track.name or "_Loss_" in track.name) and not (source / track).is_file():
            raise ValueError(f"Expected prepared AnnotSV GRCh38 track {track}")

    def copy_track(src, dest):
        track = Path(src).relative_to(source)
        if track in TRACKS:
            counts[str(track)] = filter_bed(Path(src), Path(dest), *TRACKS[track])
        elif track.parent in (PATHOGENIC, SMALL, BENIGN) and track.match("clinvar*.vcf.gz"):
            # AnnotSV would otherwise import the raw file at startup.
            return
        else:
            shutil.copyfile(src, dest)

    # AnnotSV can update its databases. Never share writable links with the
    # reference or other runs. Coordinate-to-gene lookup tables remain valid.
    shutil.copytree(source, destination, copy_function=copy_track)
    return counts


if __name__ == "__main__":
    counts = prepare(Path("annotations"), Path("filtered"))
    Path("annotsv.no_clinvar.json").write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n")
