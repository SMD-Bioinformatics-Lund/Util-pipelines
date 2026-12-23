#!/usr/bin/env python3
"""Run one gCNV stage in its own Nextflow work directory."""

import argparse
import csv
import json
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


def gatk(java_memory_mb, tool, *args):
    subprocess.run(["gatk", "--java-options", f"-Xmx{java_memory_mb}m -XX:-UsePerfData",
                    tool, *map(str, args)], check=True)


def collect_counts(java_memory_mb, olwgs, allosomal_contigs):
    if olwgs:
        import olwgs_case
        dictionary, contigs = olwgs_case.counting_reference()
        regions, counts = "counting.interval_list", "bam.counts.tsv"
    else:
        Path("reference.dict").symlink_to("model.dict")
        contigs = dict(allosomes=allosomal_contigs)
        regions, counts = "model.interval_list", "counts.tsv"
    gatk(java_memory_mb, "CollectReadCounts", "-I", "reads.bam", "-R", "reference.fa", "-L", regions,
         "--interval-merging-rule", "OVERLAPPING_ONLY", "--format", "TSV", "-O", counts)
    if olwgs:
        olwgs_case.model_counts(contigs["names"], dictionary)
    Path("contigs.json").write_text(json.dumps(contigs))


def infer_ploidy(java_memory_mb):
    models = sorted(Path("models").iterdir())
    if not models or any(not model.is_dir() for model in models):
        raise ValueError("Every CNV model shard must be an extracted model directory")
    if not Path("ploidy-model").is_dir():
        raise ValueError("The ploidy model must be an extracted model directory")
    if len({model.resolve() for model in models}) != len(models):
        raise ValueError("Duplicate model shards")
    validate_intervals("counts.tsv", "ploidy-model", models)
    Path("gcnv_case").mkdir()
    gatk(java_memory_mb, "DetermineGermlineContigPloidy", "--input", "counts.tsv",
         "--model", "ploidy-model", "--output", "gcnv_case", "--output-prefix", "ploidy")


def call_shard(java_memory_mb):
    Path("gcnv_case").mkdir()
    gatk(java_memory_mb, "GermlineCNVCaller", "--run-mode", "CASE", "--input", "counts.tsv",
         "--contig-ploidy-calls", "ploidy-calls", "--model", "model",
         "--output", "gcnv_case", "--output-prefix", "shard")


def postprocess(java_memory_mb, sample, min_quality):
    from prepare_gcnv_vcf import prepare

    contigs = json.loads(Path("contigs.json").read_text())
    output = Path("gcnv_case")
    output.mkdir()
    args = ["--contig-ploidy-calls", "ploidy-calls", "--sample-index", "0",
            "--sequence-dictionary", "model.dict",
            "--output-genotyped-intervals", output / "intervals.vcf",
            "--output-genotyped-segments", output / "segments.vcf",
            "--output-denoised-copy-ratios", output / "denoised_copy_ratios.tsv"]
    for contig in contigs["allosomes"].split(","):
        if contig.strip():
            args += ["--allosomal-contig", contig.strip()]
    # Nextflow stages both lists with the same ordinal names after ordering by model index.
    models = sorted(Path("models").iterdir())
    if not models or [p.name for p in models] != sorted(p.name for p in Path("calls").iterdir()):
        raise ValueError("Expected one call directory per model shard")
    for model in models:
        args += ["--model-shard-path", model, "--calls-shard-path", Path("calls") / model.name]
    gatk(java_memory_mb, "PostprocessGermlineCNVCalls", *args)

    vcf = "model.vcf" if "names" in contigs else "gatk.vcf"
    prepare(output / "segments.vcf", vcf, sample, "gcnv.audit.tsv", min_quality,
            "ploidy-calls/SAMPLE_0/contig_ploidy.tsv", contigs["allosomes"])
    if "names" in contigs:
        from olwgs_case import benchmark_vcf
        benchmark_vcf(contigs["names"], contigs["reference"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java-memory-mb", type=int, required=True)
    stages = parser.add_subparsers(dest="stage")
    stages.required = True
    counts = stages.add_parser("counts")
    counts.add_argument("--olwgs", action="store_true")
    counts.add_argument("--allosomal-contigs", default="chrX,chrY")
    stages.add_parser("ploidy")
    stages.add_parser("shard")
    post = stages.add_parser("postprocess")
    post.add_argument("--sample", required=True)
    post.add_argument("--min-quality", type=float, required=True)
    options = vars(parser.parse_args())
    commands = {"counts": collect_counts, "ploidy": infer_ploidy, "shard": call_shard, "postprocess": postprocess}
    stage = options.pop("stage")
    commands[stage](**options)


if __name__ == "__main__":
    main()
