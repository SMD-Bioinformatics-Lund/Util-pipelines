#!/usr/bin/env python3
"""Attach GENMOD singleton model evidence while retaining the original alleles."""

import argparse
from collections import Counter
import os
from pathlib import Path
import subprocess

from genmod.vcf_tools import get_variant_id


MODEL_FIELDS = ("GeneticModels", "ModelScore")


def variant_key(columns):
    return get_variant_id(dict(zip(("CHROM", "POS", "ID", "REF", "ALT"), columns[:5])))


def write_model_input():
    # GENMOD batches by CHROM/POS/REF/ALT, which can collapse symbolic SVs with different ENDs.
    with open("regions.vcf") as source:
        counts = Counter(variant_key(line.split("\t", 5)) for line in source if not line.startswith("#"))
    reserved = set(counts)
    representatives = {}
    seen = {}
    with open("regions.vcf") as source, open("model_input.vcf", "w") as output:
        for number, line in enumerate(source, 1):
            if line.startswith("#"):
                output.write(line)
                continue
            columns = line.rstrip("\n").split("\t")
            identifier = columns[2]
            key = variant_key(columns)
            representatives[identifier] = identifier
            if counts[key] > 1:
                # Identical rows with distinct IDs share inheritance evidence and cannot partner with themselves.
                signature = tuple(columns[:2] + columns[3:])
                if signature in seen:
                    representatives[identifier] = seen[signature]
                    continue
                seen[signature] = identifier
                columns[4] = f"<SV:GENMOD_{number}>"
                while variant_key(columns) in reserved:
                    columns[4] = columns[4][:-1] + "_>"
                reserved.add(variant_key(columns))
            output.write("\t".join(columns) + "\n")
    return representatives


def attach_evidence(representatives):
    evidence = {}
    headers = []
    with open("model_output.vcf") as source:
        for line in source:
            if line.startswith("#"):
                if any(line.startswith(f"##INFO=<ID={field},") for field in MODEL_FIELDS):
                    headers.append(line)
                continue
            columns = line.rstrip("\n").split("\t")
            identifier = columns[2]
            if identifier in evidence:
                raise ValueError(f"GENMOD models returned a duplicate ID {identifier}")
            tags = [item for item in columns[7].split(";") if item.partition("=")[0] in MODEL_FIELDS]
            evidence[identifier] = (columns[:2], columns[3], columns[8:], tags)
    if len(headers) != len(MODEL_FIELDS) or evidence.keys() != set(representatives.values()):
        raise ValueError("GENMOD models changed the allele count or omitted inheritance headers")

    with open("annotations.vcf") as source, open("modeled.vcf", "w") as output:
        for line in source:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    output.writelines(headers)
                output.write(line)
                continue
            columns = line.rstrip("\n").split("\t")
            identifier = columns[2]
            chrom_pos, ref, genotype, tags = evidence[representatives[identifier]]
            if (columns[:2], columns[3], columns[8:]) != (chrom_pos, ref, genotype):
                raise ValueError(f"GENMOD models changed allele position or genotype for {identifier}")
            if tags:
                columns[7] = ";".join(([columns[7]] if columns[7] != "." else []) + tags)
            output.write("\t".join(columns) + "\n")


def model(sample, sex, processes):
    with open("annotations.vcf") as source:
        empty = all(line.startswith("#") for line in source)
    if empty:
        with open("annotations.vcf") as source, open("modeled.vcf", "w") as output:
            for line in source:
                if line.startswith("#CHROM"):
                    for field in MODEL_FIELDS:
                        output.write(f'##INFO=<ID={field},Number=.,Type=String,Description="{field} by family">\n')
                output.write(line)
        return

    Path("singleton.ped").write_text(f"{sample}\t{sample}\t0\t0\t{sex}\t2\n")
    subprocess.run(["genmod", "annotate", "--annotate_regions", "--genome-build", "38", "--temp_dir", ".",
                    "--outfile", "regions.vcf", "annotations.vcf"], check=True)
    representatives = write_model_input()
    # Give the multiprocessing socket a short path to the configured scratch directory.
    # GENMOD and its workers inherit the directory descriptor.
    scratch_fd = os.open(os.environ.get("TMPDIR") or ".", os.O_RDONLY | os.O_DIRECTORY)
    try:
        model_env = dict(os.environ, TMPDIR=f"/proc/self/fd/{scratch_fd}")
        subprocess.run(["genmod", "models", "--family_file", "singleton.ped", "--reduced_penetrance",
                        "reduced_penetrance.tsv", "--temp_dir", ".", "--processes", str(processes),
                        "--outfile", "model_output.vcf", "model_input.vcf"],
                       check=True, env=model_env, pass_fds=(scratch_fd,))
    finally:
        os.close(scratch_fd)
    attach_evidence(representatives)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--sex", choices=("0", "1", "2"), required=True)
    parser.add_argument("--processes", type=int, required=True)
    args = parser.parse_args()
    model(args.sample, args.sex, args.processes)
