#!/usr/bin/env python3
"""Copy native GENMOD results onto the annotated VCF and export ranked TSV."""

import argparse
import csv

import pysam


RANK_FIELDS = ("RankScore", "RankResult")


def variant_key(record, sample):
    call = record.samples[sample]
    return record.contig, record.start, record.stop, record.ref, record.alts, call.get("GT"), call.phased


def string_value(value):
    return value[0] if isinstance(value, tuple) else value


def export(sample):
    with pysam.VariantFile("scored.vcf") as scored:
        if list(scored.header.samples) != [sample]:
            raise ValueError("GENMOD output changed the sample name")
        ranks = {record.id: (variant_key(record, sample), {key: record.info[key] for key in RANK_FIELDS})
                 for record in scored}
        score_header = scored.header.copy()

    rows = []
    with pysam.VariantFile("annotations.vcf") as annotated:
        header = annotated.header.copy()
        for key in RANK_FIELDS:
            if key in score_header.info:
                info = score_header.info[key]
                header.info.add(key, info.number, info.type, info.description)

        with pysam.VariantFile("ranked.vcf.gz", "wz", header=header) as output:
            for record in annotated:
                key, values = ranks.pop(record.id)
                if key != variant_key(record, sample):
                    raise ValueError(f"GENMOD changed allele or genotype identity for {record.id}")
                record.translate(header)
                for field, value in values.items():
                    record.info[field] = value
                score = float(str(string_value(values["RankScore"])).rsplit(":", 1)[-1])
                parts = str(string_value(values["RankResult"]))
                if abs(sum(float(part) for part in parts.split("|")) - score) > 1e-6:
                    raise ValueError(f"GENMOD components do not sum to RankScore for {record.id}")
                rows.append((sample, record.contig, record.pos, record.id, record.info.get("SVTYPE"), score, parts))
                output.write(record)
        if ranks:
            raise ValueError("GENMOD produced scores for records absent from its input")

    pysam.tabix_index("ranked.vcf.gz", preset="vcf", force=True)
    rows.sort(key=lambda row: (-row[5], row[1], row[2], row[3]))
    with open("ranked.tsv", "w") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(("sample", "chrom", "pos", "id", "svtype", "rank_score", "rank_components"))
        table.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    export(parser.parse_args().sample)
