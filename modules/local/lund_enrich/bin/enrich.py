#!/usr/bin/env python3
"""Join annotation evidence onto the original alleles for Lund SV scoring."""

import argparse
from collections import defaultdict
import gzip
import math
from pathlib import Path
from urllib.parse import quote

import pysam
from pysam import bcftools

from annotsv_join import AnnotSVTable


DBVAR_FIELDS = ("dbvar", "dbVar_status", "CLNSIG", "CLNASS", "CLNACC")
ANNOTSV_FIELDS = {
    "ACMG_class": ("Integer", "AnnotSV ACMG class"),
    "AnnotSV_ranking_score": ("Float", "AnnotSV ranking subtotal"),
    "AnnotSV_ranking_criteria": ("String", "Percent-encoded AnnotSV ranking criteria"),
}
LUND_FIELDS = {
    "OMIM_morbid": ("String", "VEP gene overlaps the OMIM morbid gene list"),
    "HOMHEM": ("String", "Homozygous or hemizygous deletion"),
    "GQC": ("Integer", "GATK-only genotype quality"),
    "MANTAPENALTY": ("Integer", "Manta-only SV above 100 kb"),
    "AFRQ": ("Float", "Local cohort SV frequency"),
    "dbVar_status": ("String", "dbVar pathogenicity status"),
}


def annotations_by_id(path, fields):
    with pysam.VariantFile(str(path)) as vcf:
        rows = {}
        for record in vcf:
            if record.id in rows:
                raise ValueError(f"{path} produced duplicate annotation rows for {record.id}")
            rows[record.id] = {key: record.info[key] for key in fields if key in record.info}
        return vcf.header.copy(), rows


def add_headers(header, source, fields):
    for key in fields:
        if key in source.info and key not in header.info:
            item = source.info[key]
            header.info.add(key, item.number, item.type, item.description)


def contig_alias(name):
    name = name.removeprefix("chr")
    return "MT" if name in ("M", "MT") else name


def index_dbvar_bed(source, destination, contigs):
    aliases = defaultdict(list)
    for chrom in contigs:
        aliases[contig_alias(chrom)].append(chrom)
    with source.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    rows = []
    with opener(source, "rt") as bed:
        for line in bed:
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            row = line.rstrip("\r\n").split("\t")
            if len(row) < 8 or not 0 <= int(row[1]) <= int(row[2]):
                raise ValueError(f"Expected eight columns and valid BED coordinates in {source}")
            matches = [row[0]] if row[0] in contigs else aliases.get(contig_alias(row[0]), [])
            if len(matches) > 1:
                raise ValueError(f"Ambiguous dbVar chromosome alias {row[0]}")
            if matches:
                row[0] = matches[0]
                rows.append(row[:8])
    if not rows:
        return False
    rows.sort(key=lambda row: (row[0], int(row[1])))
    with pysam.BGZFile(str(destination), "w") as bed:
        for row in rows:
            bed.write(("\t".join(row) + "\n").encode())
    pysam.tabix_index(str(destination), preset="bed", force=True)
    return True


def dbvar_annotations(directory, header):
    header_lines = (directory / "headers.txt").read_text().splitlines()
    for line in header_lines:
        if line.startswith("##INFO="):
            header.add_line(line)
    annotations = {}
    for kind, allowed in (("del", {"DEL"}), ("dup", {"DUP", "TDUP"}), ("ins", {"INS"})):
        bed = Path(f"{kind}.bed.gz")
        if not index_dbvar_bed(directory / kind, bed, header.contigs):
            continue
        out = Path(f"{kind}.annotated.vcf")
        bcftools.annotate(
            "-a", str(bed), "-h", str(directory / "headers.txt"), "-c", ",".join(("CHROM", "FROM", "TO", *DBVAR_FIELDS)),
            "--min-overlap", "0.7", "-Ov", "-o", str(out), "variants.vcf", catch_stdout=False,
        )
        with pysam.VariantFile(str(out)) as vcf:
            for record in vcf:
                if record.info.get("SVTYPE") in allowed:
                    annotations[record.id] = {key: record.info[key] for key in DBVAR_FIELDS if key in record.info}
    return annotations


def add_annotsv(record, tables):
    if record.info.get("SVTYPE") not in ("DEL", "DUP", "TDUP"):
        return
    for suffix, table in tables.items():
        values = table.lookup(record)
        if suffix and ("ACMG_class" in values) != ("ACMG_class" in record.info):
            raise ValueError(f"Only one AnnotSV report classified allele {record.id}")
        if "ACMG_class" in values:
            record.info["ACMG_class" + suffix] = int(values["ACMG_class"])
        if "AnnotSV_ranking_score" in values:
            score = float(values["AnnotSV_ranking_score"])
            if not math.isfinite(score):
                raise ValueError(f"Non-finite AnnotSV ranking score for {record.id}")
            record.info["AnnotSV_ranking_score" + suffix] = score
        if "AnnotSV_ranking_criteria" in values:
            # Native criteria contain spaces, commas and semicolons reserved by VCF.
            record.info["AnnotSV_ranking_criteria" + suffix] = quote(values["AnnotSV_ranking_criteria"], safe="()/")


def add_lund_fields(record, sample, sex, csq, csq_fields, morbid, annotsv):
    symbol = csq_fields["SYMBOL"]
    transcripts = [entry.split("|") for entry in csq]
    genes = {fields[symbol] for fields in transcripts if len(fields) > symbol}
    if morbid.intersection(genes):
        record.info["OMIM_morbid"] = "yes"

    kind = record.info.get("SVTYPE")
    add_annotsv(record, annotsv)
    call = record.samples[sample]
    gt = call.get("GT") or ()
    if kind == "DEL" and gt and all(a is not None for a in gt):
        dosage = sum(gt)
        if record.contig.removeprefix("chr") == "X":
            loss = (sex in ("1", "M") and dosage > 0) or (sex in ("2", "F") and dosage == 2)
        else:
            loss = dosage == 2
        if loss:
            record.info["HOMHEM"] = "LOSS"

    callers = str(record.info["set"]).lower() if "set" in record.info else ""
    recognized = {name for name in ("gatk", "manta", "tiddit") if name in callers}
    if recognized == {"gatk"}:
        qs = call.get("QS")
        if qs not in (None, "."):
            record.info["GQC"] = int(qs)
    if recognized == {"manta"} and "SVLEN" in record.info:
        size = record.info["SVLEN"]
        if isinstance(size, tuple):
            size = size[0]
        if size is not None and abs(size) > 100_000:
            record.info["MANTAPENALTY"] = 1


def add_pli(record, transcripts, index):
    values = []
    for transcript in transcripts:
        fields = transcript.split("|")
        if index < len(fields) and fields[index] not in ("", "."):
            value = float(fields[index])
            if not math.isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f"VEP pLI_gene_value must be between 0 and 1 for {record.id}")
            values.append(value)
    if values:
        record.info["most_severe_pli"] = round(max(values), 2)


def enrich(args):
    paired = args.annotsv_no_clinvar or args.annotsv_no_clinvar_dbvar
    annotsv_fields = tuple(ANNOTSV_FIELDS) if paired else ("ACMG_class",)
    annotsv = {"": AnnotSVTable.read("annotsv.tsv", annotsv_fields)}
    if args.annotsv_no_clinvar:
        annotsv["_no_clinvar"] = AnnotSVTable.read(args.annotsv_no_clinvar, annotsv_fields)
    if args.annotsv_no_clinvar_dbvar:
        filtered = AnnotSVTable.read(args.annotsv_no_clinvar_dbvar, annotsv_fields, check_no_catalogues=True)
        if filtered.by_id.keys() != annotsv[""].by_id.keys():
            raise ValueError("AnnotSV without ClinVar and dbVar returned different allele IDs")
        annotsv["_no_clinvar_dbvar"] = filtered
    morbid = set(args.omim.read_text().splitlines()) if args.omim else set()
    vep_header, consequences = annotations_by_id("vep.vcf", ["CSQ"])
    csq_fields = {}
    if "CSQ" in vep_header.info:
        fields = vep_header.info["CSQ"].description.rsplit("Format: ", 1)[-1].split("|")
        csq_fields = {name: index for index, name in enumerate(fields)}
    with pysam.VariantFile("variants.vcf") as source:
        header = source.header.copy()
        # Refresh the new comparison fields here so the pre-VEP preparation
        # script and its cached outputs can be reused on existing callsets.
        stale = [name + "_no_clinvar_dbvar" for name in ANNOTSV_FIELDS
                 if name + "_no_clinvar_dbvar" in header.info]
        for key in stale:
            header.info.remove_header(key)
        if stale:
            header = header.copy()  # Rebuild pysam's INFO index before reusing the names.
        add_headers(header, vep_header, ["CSQ"])
        if consequences and not {"SYMBOL", "Consequence", "gnomad_AF"} <= csq_fields.keys():
            raise ValueError("VEP CSQ must include SYMBOL, Consequence and gnomad_AF for the Lund model")
        if "CSQ" not in header.info:
            fields = "Allele|Consequence|SYMBOL|gnomad_AF"
            if args.pli:
                fields += "|pLI_gene_value"
            header.info.add("CSQ", ".", "String", "VEP annotations. Format: " + fields)
        if args.pli:
            if consequences and "pLI_gene_value" not in csq_fields:
                raise ValueError("VEP CSQ must include pLI_gene_value for the enabled rank model")
            header.info.add("most_severe_pli", 1, "Float", "Highest transcript pLI rounded to two decimals")
        artefacts = {}
        if args.artefact:
            artefact_header, artefacts = annotations_by_id(args.artefact, ["ACOUNT", "AFRQ"])
            add_headers(header, artefact_header, ["ACOUNT", "AFRQ"])
        dbvar = dbvar_annotations(args.dbvar, header) if args.dbvar else {}
        for suffix in annotsv:
            for name in annotsv_fields:
                kind, description = ANNOTSV_FIELDS[name]
                if suffix == "_no_clinvar_dbvar":
                    description += " without direct ClinVar or dbVar evidence"
                elif suffix:
                    description += " without direct ClinVar evidence"
                header.info.add(name + suffix, 1, kind, description)
        for name, (kind, description) in LUND_FIELDS.items():
            if name not in header.info:
                header.info.add(name, 1, kind, description)

        with (pysam.VariantFile("annotations.vcf", "w", header=header) as scored,
              pysam.VariantFile("unannotated.vcf.gz", "wz", header=header) as unannotated):
            for record in source:
                csq = consequences.pop(record.id, {}).get("CSQ")
                for key in stale:
                    if key in record.info:
                        del record.info[key]
                record.translate(header)
                if not csq:
                    unannotated.write(record)
                    continue
                record.info["CSQ"] = csq
                for field, value in (artefacts.get(record.id, {}) | dbvar.get(record.id, {})).items():
                    record.info[field] = value
                transcripts = (csq,) if isinstance(csq, str) else csq
                add_lund_fields(record, args.sample, args.sex, transcripts, csq_fields, morbid, annotsv)
                if args.pli:
                    add_pli(record, transcripts, csq_fields["pLI_gene_value"])
                scored.write(record)
        if consequences:
            raise ValueError("VEP returned IDs that are absent from its input VCF")
    pysam.tabix_index("unannotated.vcf.gz", preset="vcf", force=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--sex", required=True)
    parser.add_argument("--omim", type=Path)
    parser.add_argument("--dbvar", type=Path)
    parser.add_argument("--artefact", type=Path)
    parser.add_argument("--annotsv-no-clinvar", type=Path)
    parser.add_argument("--annotsv-no-clinvar-dbvar", type=Path)
    parser.add_argument("--pli", action="store_true")
    enrich(parser.parse_args())
