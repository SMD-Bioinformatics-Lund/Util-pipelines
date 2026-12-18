"""Use the BAM reference for counting and reporting, the OLWGS dictionary for inference.

Run only in a dedicated Nextflow task directory. All inputs are read-only.
"""

import argparse
import gzip
from pathlib import Path
import subprocess


def sequences(lines):
    contigs = {}
    for line in lines:
        if line.startswith("@SQ\t"):
            fields = dict(tag.split(":", 1) for tag in line.rstrip().split("\t")[1:])
            name = fields["SN"]
            if name in contigs:
                raise ValueError(f"Duplicate dictionary contig {name}")
            contigs[name] = int(fields["LN"])
    if not contigs:
        raise ValueError("Empty sequence dictionary")
    return contigs


def aliases(model, reference):
    """Map only exact names and canonical human chromosome aliases of equal length."""
    names = {}
    canonical = [str(i) for i in range(1, 23)] + ["X", "Y"]
    for name in model:
        candidates = [name]
        bare = name[3:] if name.startswith("chr") else name
        if bare in canonical:
            candidates = [bare, "chr" + bare]
        elif bare in ("M", "MT"):
            candidates = ["M", "MT", "chrM", "chrMT"]
        matches = [c for c in candidates if c in reference]
        if not matches:
            continue  # Some unused dictionary entries differ between reference assemblies.
        if len(matches) != 1 or matches[0] in names.values() or model[name] != reference[matches[0]]:
            raise ValueError(f"Ambiguous contig or length mismatch for {name}")
        names[name] = matches[0]
    return names


def translated(name, names):
    if name not in names:
        raise ValueError(f"No matching reference contig for {name}. Check the model and BAM assemblies")
    return names[name]


def counting_intervals(model, names, header):
    path = Path("model.interval_list")
    with path.open("rb") as source:
        opener = gzip.open if source.read(2) == b"\x1f\x8b" else open
    with opener(path, "rt") as source, open("counting.interval_list", "w") as out:
        out.write(header)
        used = set()
        for line in source:
            if line.startswith("@SQ\t"):
                name, length = next(iter(sequences([line]).items()))
                if name in model and model[name] != length:
                    raise ValueError(f"OLWGS dictionary and counting intervals disagree on {name}")
            if line.startswith("@") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 5 or not 1 <= int(fields[1]) <= int(fields[2]) <= model.get(fields[0], 0):
                raise ValueError("Expected Picard interval_list records within the OLWGS dictionary")
            used.add(fields[0])
            fields[0] = translated(fields[0], names)
            out.write("\t".join(fields) + "\n")
        if not used:
            raise ValueError("Empty OLWGS counting intervals")
    return used


def model_counts(names, dictionary):
    reverse = {value: key for key, value in names.items()}
    with open("bam.counts.tsv") as source, open("counts.tsv", "w") as out:
        out.write("@HD\tVN:1.6\tSO:coordinate\n")
        out.writelines(line + "\n" for line in dictionary if line.startswith("@SQ\t"))
        for line in source:
            if line.startswith(("@HD\t", "@SQ\t")):
                continue
            if line.startswith(("@", "CONTIG\t")):
                out.write(line)
            else:
                name, rest = line.split("\t", 1)
                out.write(translated(name, reverse) + "\t" + rest)


def benchmark_vcf(names, reference):
    with open("model.vcf") as source, open("gatk.vcf", "w") as out:
        for line in source:
            if line.startswith(("##contig=", "##reference=")):
                continue
            if line.startswith("#CHROM"):
                for name, length in reference.items():
                    out.write(f"##contig=<ID={name},length={length}>\n")
            if line.startswith("#"):
                out.write(line)
            else:
                name, rest = line.split("\t", 1)
                out.write(translated(name, names) + "\t" + rest)


def main(sample, min_quality, java_memory_mb, ploidy_java_memory_mb):
    from run_gcnv_case import run_case
    from prepare_gcnv_vcf import prepare

    dictionary = Path("model.dict").read_text().splitlines()
    model = sequences(dictionary)
    with open("reference.fa.fai") as stream:
        reference = {name: int(length) for name, length, *_ in (line.split() for line in stream)}
    names = aliases(model, reference)
    header = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(
        f"@SQ\tSN:{name}\tLN:{length}\n" for name, length in reference.items())
    Path("reference.dict").write_text(header)
    used = counting_intervals(model, names, header)
    allosomes = ",".join(name for name in ("X", "Y", "chrX", "chrY") if name in used)
    subprocess.run(["gatk", "--java-options", f"-Xmx{ploidy_java_memory_mb}m -XX:-UsePerfData", "CollectReadCounts",
                    "-I", "reads.bam", "-R", "reference.fa", "-L", "counting.interval_list",
                    "--interval-merging-rule", "OVERLAPPING_ONLY", "--format", "TSV",
                    "-O", "bam.counts.tsv"], check=True)
    model_counts(names, dictionary)
    run_case("counts.tsv", "ploidy-model", sorted(Path("models").iterdir()), "model.dict",
             "gcnv_case", allosomes, java_memory_mb, ploidy_java_memory_mb)
    prepare("gcnv_case/segments.vcf", "model.vcf", sample, "gcnv.audit.tsv", min_quality,
            "gcnv_case/ploidy-calls/SAMPLE_0/contig_ploidy.tsv", allosomes)
    benchmark_vcf(names, reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--min-quality", type=float, default=0)
    parser.add_argument("--java-memory-mb", type=int, required=True)
    parser.add_argument("--ploidy-java-memory-mb", type=int, required=True)
    main(**vars(parser.parse_args()))
