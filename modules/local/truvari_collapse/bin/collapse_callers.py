#!/usr/bin/env python3
"""Use Truvari to choose representatives while retaining the original caller records."""

import argparse
from collections import Counter
from pathlib import Path
import subprocess
import sys

import pysam
from pysam import bcftools
import truvari


MERGE_TYPES = {truvari.SV.DEL, truvari.SV.DUP, truvari.SV.INS, truvari.SV.INV}
PROVENANCE = {
    "TRUVARI_CALLER": "Caller that produced this record",
    "TRUVARI_CLUSTER": "Shared identifier for a kept record and its collapsed matches",
}


def output_header(headers):
    combined = headers[0].copy()
    for header in headers[1:]:
        combined.merge(header)
    widened = pysam.VariantHeader()
    for section in ("info", "formats"):
        for key in getattr(combined, section):
            definitions = [getattr(header, section)[key] for header in headers if key in getattr(header, section)]
            if len({field.type for field in definitions}) > 1:
                raise ValueError(f"Incompatible VCF {section} types for {key}")
            if len({field.number for field in definitions}) > 1:
                field = definitions[0]
                getattr(widened, section).add(key, ".", field.type, field.description)
    for key, description in PROVENANCE.items():
        if key in combined.info:
            raise ValueError(f"The input already declares {key}; supply independent caller VCFs")
        combined.info.add(key, 1, "String", description)
    # Emit one compatible definition for fields such as SVLEN (Number=A versus Number=1).
    replacements = {
        (record.key, record.get("ID")): str(record)
        for record in widened.records if record.key in {"INFO", "FORMAT"}
    }
    definitions = "".join(
        replacements.get((record.key, record.get("ID")), str(record)) for record in combined.records
    )
    return definitions + str(combined).splitlines(keepends=True)[-1]


def prepare_candidates(callers, sample):
    header = pysam.VariantHeader()
    header.add_samples(callers)
    header.add_line('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">')
    header.info.add("SVTYPE", 1, "String", "SV type")
    header.info.add("SVLEN", 1, "Integer", "SV length")
    header.formats.add("GT", 1, "String", "Genotype")
    with pysam.FastaFile("reference.fa") as reference:
        lengths = dict(zip(reference.references, reference.lengths))
    for chrom, length in lengths.items():
        header.contigs.add(chrom, length=length)

    headers = []
    originals = []
    candidates = set()
    outside_reference = Counter()
    with pysam.VariantFile("candidates.unsorted.vcf", "w", header=header) as output:
        for caller in callers:
            with pysam.VariantFile(f"{caller}.vcf.gz") as source:
                if list(source.header.samples) != [sample] or "GT" not in source.header.formats:
                    raise ValueError(f"{caller} must have one matching sample column with FORMAT/GT")
                headers.append(source.header.copy())
                for record in source:
                    chrom = record.contig
                    if chrom not in lengths or source.header.contigs[chrom].length not in (None, lengths[chrom]):
                        raise ValueError(f"{caller} does not match the reference at {chrom}:{record.pos}")
                    identifier = str(len(originals))
                    originals.append((caller, str(record)))
                    gt = record.samples[sample].get("GT") or ()
                    if len(record.alts or ()) != 1 or 1 not in gt or set(record.filter) - {"PASS"}:
                        continue
                    variant = truvari.VariantRecord(record)
                    kind = variant.var_type()
                    if kind not in MERGE_TYPES:
                        continue
                    if record.start < 0 or record.stop > lengths[chrom]:
                        outside_reference[caller] += 1
                        continue
                    candidate = output.new_record(
                        contig=chrom, start=record.start, stop=record.stop, id=identifier,
                        alleles=record.alleles, info={"SVTYPE": kind.name, "SVLEN": variant.var_size()},
                    )
                    candidate.samples[caller]["GT"] = (0, 1)
                    output.write(candidate)
                    candidates.add(identifier)
    for caller, count in outside_reference.items():
        print(f"{caller}: retained {count} calls extending beyond the reference sequence", file=sys.stderr)
    return output_header(headers), originals, candidates


def collapse_candidates(candidates):
    if not candidates:
        return {}
    bcftools.sort("-T", "./sort.", "-Oz", "-o", "candidates.vcf.gz", "candidates.unsorted.vcf", catch_stdout=False)
    pysam.tabix_index("candidates.vcf.gz", preset="vcf", force=True)
    subprocess.run(
        ["truvari", "collapse", "--input", "candidates.vcf.gz", "--reference", "reference.fa",
         "--output", "kept.candidates.vcf", "--removed-output", "collapsed.candidates.vcf",
         "--pctovl", "0.7", "--pctsize", "0.7", "--pctseq", "0.7", "--refdist", "2000",
         "--sizemin", "50", "--sizemax", "50000", "--max-resolve", "50000", "--bnddist", "-1",
         "--keep", "first", "--gt", "all", "--no-consolidate"],
        check=True,
    )
    decisions = {}
    for removed, path in ((False, "kept.candidates.vcf"), (True, "collapsed.candidates.vcf")):
        with pysam.VariantFile(path) as output:
            for record in output:
                group = record.info["MatchId"][0] if removed else record.info.get("CollapseId")
                if record.id in decisions:
                    raise ValueError("Truvari returned more than one decision for a candidate")
                decisions[record.id] = (removed, group)
    if decisions.keys() != candidates:
        raise ValueError("Truvari did not return a decision for every candidate")
    return decisions


def merge_callers(callers, sample):
    header, originals, candidates = prepare_candidates(callers, sample)
    decisions = collapse_candidates(candidates)
    with Path("truvari.vcf").open("w") as kept, Path("collapsed.vcf").open("w") as removed:
        kept.write(header)
        removed.write(header)
        for index, (caller, row) in enumerate(originals):
            collapsed, group = decisions.get(str(index), (False, None))
            fields = row.rstrip("\n").split("\t")
            tags = [f"TRUVARI_CALLER={caller}"]
            if group:
                tags.append(f"TRUVARI_CLUSTER={group}")
            if fields[7] != ".":
                tags.insert(0, fields[7])
            fields[7] = ";".join(tags)
            (removed if collapsed else kept).write("\t".join(fields) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("callers", nargs="+")
    args = parser.parse_args()
    merge_callers(args.callers, args.sample)
