#!/usr/bin/env python3
"""Merge singleton caller VCFs using the HiFi or short-read SVDB policy."""

import argparse
from pathlib import Path
import re
import subprocess


MERGE_FIELDS = {"set", "VARID", "FOUNDBY", "svdb_origin", "SUPP_VEC"}
HIFI_CALLERS = {"sawfish", "sniffles2"}
SHORTREAD_CALLERS = {"manta", "tiddit", "gatk"}


def remove_merge_fields(source, destination):
    with source.open() as records, destination.open("w") as clean:
        for line in records:
            if line.startswith("#"):
                field = re.match(r"##INFO=<ID=([^,]+),", line)
                if not field or field[1] not in MERGE_FIELDS:
                    clean.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            kept = [item for item in cols[7].split(";") if item.split("=", 1)[0] not in MERGE_FIELDS]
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
        remove_merge_fields(native, Path(f"{caller}.within.vcf"))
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
