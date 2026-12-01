#!/usr/bin/env python3
"""Run one evaluation sample against frozen ploidy and CNV model shards."""

import argparse
import csv
from pathlib import Path
import subprocess


def intervals(path):
    with open(path) as source:
        rows = csv.DictReader((line for line in source if not line.startswith('@')), delimiter='\t')
        if not {'CONTIG', 'START', 'END'}.issubset(rows.fieldnames or []):
            raise ValueError(f"Missing interval columns in {path}")
        result = [(row['CONTIG'], int(row['START']), int(row['END'])) for row in rows]
    if len(set(result)) != len(result):
        raise ValueError(f"Duplicate intervals in {path}")
    return set(result)


def validate_intervals(counts, ploidy_model, model_shards):
    counted = intervals(counts)
    seen = set()
    for model in [Path(ploidy_model), *map(Path, model_shards)]:
        modeled = intervals(model / 'interval_list.tsv')
        if not modeled or not modeled.issubset(counted):
            raise ValueError(f"Model intervals are empty or absent from read counts: {model}")
        if model != Path(ploidy_model):
            if seen.intersection(modeled):
                raise ValueError('CNV model shards contain overlapping intervals')
            seen.update(modeled)


def run_case(counts, ploidy_model, model_shards, sequence_dictionary, output, allosomal_contigs, java_memory_mb,
             ploidy_java_memory_mb=None):
    models = [Path(model) for model in model_shards]
    if not models or any(not model.is_dir() for model in models):
        raise ValueError("Every CNV model shard must be an extracted model directory")
    if not Path(ploidy_model).is_dir():
        raise ValueError("The ploidy model must be an extracted model directory")
    if len({model.resolve() for model in models}) != len(models):
        raise ValueError("Duplicate model shards")
    validate_intervals(counts, ploidy_model, models)
    output = Path(output)
    output.mkdir()

    def gatk(tool, *args, heap_mb=java_memory_mb):
        command = ["gatk", "--java-options", f"-Xmx{heap_mb}m -XX:-UsePerfData", tool, *map(str, args)]
        subprocess.run(command, check=True)

    gatk("DetermineGermlineContigPloidy", "--input", counts,
         "--model", ploidy_model, "--output", output, "--output-prefix", "ploidy",
         heap_mb=ploidy_java_memory_mb or java_memory_mb)
    ploidy_calls = output / "ploidy-calls"
    calls = []
    for index, model in enumerate(models):
        prefix = f"shard{index:04d}"
        gatk("GermlineCNVCaller", "--run-mode", "CASE", "--input", counts,
             "--contig-ploidy-calls", ploidy_calls, "--model", model,
             "--output", output, "--output-prefix", prefix)
        calls.append(output / f"{prefix}-calls")
    args = ["--contig-ploidy-calls", str(ploidy_calls), "--sample-index", "0",
            "--sequence-dictionary", sequence_dictionary,
            "--output-genotyped-intervals", str(output / "intervals.vcf"),
            "--output-genotyped-segments", str(output / "segments.vcf"),
            "--output-denoised-copy-ratios", str(output / "denoised_copy_ratios.tsv")]
    for contig in allosomal_contigs.split(","):
        if contig.strip():
            args += ["--allosomal-contig", contig.strip()]
    for model, call in zip(models, calls):
        args += ["--model-shard-path", str(model), "--calls-shard-path", str(call)]
    gatk("PostprocessGermlineCNVCalls", *args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--ploidy-model", required=True)
    parser.add_argument("--model-shards", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--allosomal-contigs", default="chrX,chrY")
    parser.add_argument("--java-memory-mb", type=int, default=4096)
    parser.add_argument("--ploidy-java-memory-mb", type=int)
    parser.add_argument("--sequence-dictionary", required=True)
    run_case(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
