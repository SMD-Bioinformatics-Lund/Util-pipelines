#!/usr/bin/env python3
"""Merge singleton caller VCFs using the HiFi or short-read SVDB policy."""

import argparse
from pathlib import Path
import re
import subprocess


MERGE_FIELDS = {"set", "VARID", "FOUNDBY", "svdb_origin", "SUPP_VEC"}
PROVENANCE_FIELDS = ("CHROM", "POS", "QUAL", "FILTERS", "SAMPLE", "INFO")
HIFI_CALLERS = {"sawfish", "sniffles2"}
SHORTREAD_CALLERS = {"manta", "tiddit", "gatk"}


def prepare_within_merge(source, destination, caller):
    # SVDB writes the same caller tags in both passes. Preserve the first pass under distinct names.
    within_fields = {f"{caller}_{field}": f"{caller}_within_{field}" for field in PROVENANCE_FIELDS}
    with source.open() as records, destination.open("w") as clean:
        for line in records:
            if line.startswith("#"):
                field = re.match(r"##INFO=<ID=([^,]+),", line)
                if field and field[1] in MERGE_FIELDS:
                    continue
                if field and field[1] in within_fields:
                    line = line[:field.start(1)] + within_fields[field[1]] + line[field.end(1):]
                clean.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            kept = []
            for item in cols[7].split(";"):
                key, sep, value = item.partition("=")
                if key not in MERGE_FIELDS:
                    kept.append(f"{within_fields.get(key, key)}{sep}{value}")
            cols[7] = ";".join(kept) or "."
            clean.write("\t".join(cols) + "\n")


def hifi_inputs(callers):
    for caller in callers:
        native = Path(f"{caller}.within.raw.vcf")
        command = ["svdb", "--merge", "--overlap", "0.5", "--bnd_distance", "1000"]
        if caller == "sawfish":
            command.append("--no_intra")
        with native.open("w") as output:
            subprocess.run([*command, "--vcf", f"{caller}.vcf.gz"], stdout=output, check=True)
        prepare_within_merge(native, Path(f"{caller}.within.vcf"), caller)
    return [f"{caller}.within.vcf:{caller}" for caller in callers]


def merge_callers(callers):
    if set(callers) <= HIFI_CALLERS:
        options = []
        vcfs = hifi_inputs(callers)
    elif set(callers) <= SHORTREAD_CALLERS:
        options = ["--no_intra", "--pass_only", "--overlap", "0.7", "--bnd_distance", "2500",
                   "--ins_distance", "0", "--ins_svlen_ratio", "0", "--ins_seq_similarity", "0"]
        vcfs = [f"{caller}.vcf.gz:{caller}" for caller in callers]
    else:
        raise ValueError("Merge callsets from one sequencing technology per label")

    with Path("merged.vcf").open("w") as output:
        subprocess.run(
            ["svdb", "--merge", "--priority", ",".join(callers), *options, "--vcf", *vcfs],
            stdout=output,
            check=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("callers", nargs="+", choices=sorted(HIFI_CALLERS | SHORTREAD_CALLERS))
    merge_callers(parser.parse_args().callers)
