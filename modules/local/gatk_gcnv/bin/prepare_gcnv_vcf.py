#!/usr/bin/env python3
"""Adapt single-sample gCNV segments to biallelic DEL/DUP presence records.

GT is a presence indicator for overlap only; original GT is retained as OGT.
Copy number and segment quality are preserved. Genotype concordance is not
meaningful between these projected records and breakpoint caller genotypes.
"""

import argparse
import csv
import gzip
import re


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def prepare(input, output, sample_name, audit, min_quality=0, ploidy_calls=None, allosomal_contigs="chrX,chrY"):
    cardinalities = {}
    ploidies = {}
    if ploidy_calls:
        with open(ploidy_calls) as handle:
            for row in csv.DictReader((line for line in handle if not line.startswith('@')), delimiter='\t'):
                ploidies[row['CONTIG']] = int(row['PLOIDY'])
    allosomes = {contig.strip() for contig in allosomal_contigs.split(',') if contig.strip()}
    with open_text(input) as source, open(output, "w") as dest, open(audit, "w") as log:
        log.write("record_id\taction\treason\n")
        header_seen = False
        for line in source:
            if line.startswith("##"):
                match = re.match(r"##(INFO|FORMAT)=<ID=([^,]+),Number=([^,]+)", line)
                if match:
                    cardinalities[(match[1], match[2])] = match[3]
                if line.startswith("##FORMAT=<ID=GT,"):
                    dest.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Projected CNV presence genotype">\n')
                    continue
                if line.startswith(("##INFO=<ID=SVTYPE,", "##INFO=<ID=SVLEN,")):
                    continue
                dest.write(line)
                continue
            if line.startswith("#CHROM"):
                fields = line.rstrip().split("\t")
                if len(fields) != 10:
                    raise ValueError("gCNV adaptation requires exactly one sample")
                if fields[-1] != sample_name:
                    raise ValueError("The gCNV sample must match the BAM and samplesheet")
                dest.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="CNV event class">\n')
                dest.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Signed CNV segment length">\n')
                dest.write('##FORMAT=<ID=OGT,Number=1,Type=String,Description="Original gCNV genotype">\n')
                dest.write('##FILTER=<ID=LowSegmentQuality,Description="QS below configured threshold">\n')
                dest.write('##gcnvGT=Presence_only_do_not_interpret_as_allele_dosage\n')
                dest.write("\t".join(fields[:9] + [sample_name]) + "\n")
                header_seen = True
                continue
            if not line.strip():
                continue
            if not header_seen:
                raise ValueError("Missing VCF sample header")
            fields = line.rstrip().split("\t")
            if len(fields) != 10:
                raise ValueError("Malformed single-sample gCNV record")
            chrom, pos, record_id, ref, alt = fields[:5]
            alts = alt.split(",")
            formats = fields[8].split(":")
            sample = dict(zip(formats, fields[9].split(":")))
            gt = sample.get("GT", ".")
            alleles = gt.replace("|", "/").split("/")
            selected = {int(value) for value in alleles if value not in {"0", ".", ""}}
            if len(selected) > 1:
                raise ValueError(f"Ambiguous DEL/DUP genotype at {chrom}:{pos}: {gt}")
            if chrom in allosomes and chrom not in ploidies:
                raise ValueError(f"Missing inferred baseline ploidy for {chrom}")
            baseline = ploidies[chrom] if chrom in allosomes else 2
            cn = int(sample['CN'])
            if cn == baseline:
                if selected:
                    raise ValueError(f"Non-reference genotype conflicts with baseline CN at {chrom}:{pos}")
                log.write(f"{record_id}\texcluded\treference_copy_number\n")
                continue
            svtype = 'DEL' if cn < baseline else 'DUP'
            # GATK deliberately emits no-call GT for some gains and losses.
            # Determine the event from CN relative to the inferred baseline.
            if f'<{svtype}>' not in alts:
                raise ValueError(f"CN and ALT disagree at {chrom}:{pos}")
            allele = alts.index(f'<{svtype}>') + 1
            if selected and selected != {allele}:
                raise ValueError(f"CN and GT disagree at {chrom}:{pos}")
            info = dict(item.split("=", 1) if "=" in item else (item, None)
                        for item in fields[7].split(";") if item != ".")
            end = int(info["END"])
            # GATK segments use inclusive bin start/end (no preceding anchor).
            length = end - int(pos) + 1
            if length <= 0:
                raise ValueError(f"Invalid segment at {chrom}:{pos}")

            def project(kind, key, value):
                number = cardinalities.get((kind, key))
                if value in {None, "."}:
                    return value
                values = value.split(",")
                if number == "A":
                    if len(values) != len(alts):
                        raise ValueError(f"Invalid {key} cardinality at {chrom}:{pos}")
                    return values[allele - 1]
                if number == "R":
                    if len(values) != len(alts) + 1:
                        raise ValueError(f"Invalid {key} cardinality at {chrom}:{pos}")
                    return ",".join([values[0], values[allele]])
                return value

            for key in list(info):
                if cardinalities.get(("INFO", key)) == "G":
                    del info[key]
                else:
                    info[key] = project("INFO", key, info[key])
            info["SVTYPE"] = svtype
            info["SVLEN"] = str(-length if svtype == "DEL" else length)
            retained = [key for key in formats if key != "GT" and cardinalities.get(("FORMAT", key)) != "G"]
            # A consistent presence GT allows caller-union clustering even for
            # zero-copy segments; CN retains the actual inferred copy number.
            values = ["0/1", gt] + [project("FORMAT", key, sample.get(key, ".")) for key in retained]
            if min_quality:
                quality = sample.get("QS", ".")
                if quality == "." or float(quality) < min_quality:
                    fields[6] = "LowSegmentQuality" if fields[6] in {".", "PASS"} else fields[6] + ";LowSegmentQuality"
            fields[4] = alts[allele - 1]
            fields[7] = ";".join(key if value is None else f"{key}={value}" for key, value in info.items())
            fields[8] = ":".join(["GT", "OGT"] + retained)
            fields[9] = ":".join(values)
            dest.write("\t".join(fields) + "\n")
            log.write(f"{record_id}\tretained\t{svtype};GT_projected;NumberG_removed\n")
        if not header_seen:
            raise ValueError("Missing VCF sample header")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "output", "sample-name", "audit"):
        parser.add_argument(f"--{name}", required=True)
    parser.add_argument("--min-quality", type=float, default=0)
    parser.add_argument("--ploidy-calls")
    parser.add_argument("--allosomal-contigs", default="chrX,chrY")
    prepare(**vars(parser.parse_args()))
