#!/usr/bin/env python3
"""Prepare single-sample, biallelic SVs for annotation and retain breakends."""

import argparse
from pathlib import Path

import pysam


RESET_INFO = {
    "CSQ", "ACMG_class", "OMIM_morbid", "HOMHEM", "GQC", "MANTAPENALTY",
    "ACMG_class_no_clinvar", "AnnotSV_ranking_score", "AnnotSV_ranking_score_no_clinvar",
    "AnnotSV_ranking_criteria", "AnnotSV_ranking_criteria_no_clinvar",
    "ACOUNT", "AFRQ", "dbvar", "dbVar_status", "CLNSIG", "CLNASS", "CLNACC",
    "RankScore", "RankResult", "RankScorePop", "RankScoreNormalized", "RankScoreMinMax",
    "GeneticModel", "LR_ANNOTATION_STATUS",
}


def prepare(sample, pli, inheritance):
    with Path("reference.fa.fai").open() as fai:
        lengths = {row[0]: int(row[1]) for row in (line.split("\t") for line in fai)}
    with pysam.VariantFile("input.vcf") as source:
        if list(source.header.samples) != [sample] or "GT" not in source.header.formats:
            raise ValueError("The VCF must contain exactly the CSV sample and declare FORMAT/GT")
        for contig, item in source.header.contigs.items():
            if contig not in lengths or item.length not in (None, lengths[contig]):
                raise ValueError(f"VCF and reference disagree for contig {contig}")
        header = source.header.copy()
        reset_info = RESET_INFO.copy()
        if pli:
            reset_info.add("most_severe_pli")
        if inheritance:
            reset_info.update(("Annotation", "GeneticModels", "ModelScore", "Compounds"))
        clear = [key for key in header.info
                 if key in reset_info or key.startswith(("POP_", "LR_GIAB_"))]
        for key in clear:
            header.info.remove_header(key)
        if "SVTYPE" not in header.info:
            header.info.add("SVTYPE", 1, "String", "Structural variant type")

        with (pysam.VariantFile("variants.vcf", "w", header=header) as variants,
              pysam.VariantFile("breakends.vcf.gz", "wz", header=header) as breakends):
            for record in source:
                if record.contig not in lengths or not 0 <= record.start < record.stop <= lengths[record.contig]:
                    raise ValueError(f"Record outside the reference at {record.contig}:{record.pos}")
                if len(record.alts or ()) != 1:
                    raise ValueError(f"Split multiallelic records before annotation at {record.contig}:{record.pos}")

                alt = record.alts[0]
                kind = record.info.get("SVTYPE") if "SVTYPE" in source.header.info else None
                is_breakend = kind in ("BND", "TRA") or "[" in alt or "]" in alt or (
                    len(alt) > 1 and (alt.startswith(".") or alt.endswith(".")))
                if not is_breakend and set(record.filter) - {"PASS"}:
                    continue
                difference = len(alt) - len(record.ref)
                if not is_breakend and not (alt.startswith("<") and alt.endswith(">")) and abs(difference) < 50:
                    if kind in (None, "SNV", "SNP", "MNV", "INDEL"):
                        raise ValueError(f"Expected SVs of at least 50 bp at {record.contig}:{record.pos}")

                for key in clear:
                    if key in record.info:
                        del record.info[key]
                record.translate(header)
                if not kind:
                    if is_breakend:
                        kind = "BND"
                    elif alt.startswith("<") and alt.endswith(">"):
                        kind = alt[1:-1].split(":")[0]
                    else:
                        kind = "INS" if difference > 0 else "DEL"
                    record.info["SVTYPE"] = kind
                (breakends if is_breakend else variants).write(record)

    pysam.tabix_index("breakends.vcf.gz", preset="vcf", force=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--refresh-pli", action="store_true")
    parser.add_argument("--refresh-inheritance", action="store_true")
    args = parser.parse_args()
    prepare(args.sample, args.refresh_pli, args.refresh_inheritance)
