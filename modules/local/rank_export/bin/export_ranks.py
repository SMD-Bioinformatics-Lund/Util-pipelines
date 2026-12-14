#!/usr/bin/env python3
"""Copy native GENMOD results onto the annotated VCF and export ranked TSV."""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

import pysam


RANK_FIELDS = ("RankScore", "RankResult")


def variant_key(record, sample):
    call = record.samples[sample]
    return record.contig, record.start, record.stop, record.ref, record.alts, call.get("GT"), call.phased


def string_value(value):
    return value[0] if isinstance(value, tuple) else value


def observed(record, rule, csq_format):
    key = rule["info_key"]
    if key not in record.info:
        return False
    value = record.info[key]
    values = value if isinstance(value, tuple) else (value,)
    if key == "CSQ":
        index = csq_format[rule["csq_key"]]
        fields = (entry.split("|") for entry in values if entry)
        values = (entry[index] for entry in fields if index < len(entry))
    return any(item not in (None, "", ".") for item in values)


def export(sample):
    model = json.loads(Path("model.json").read_text())
    query = json.loads(Path("query_identity.json").read_text())
    categories = model["categories"]
    info_rules = [rule for rule in model["rules"] if rule["field"] == "INFO"]
    coverage = Counter()
    with pysam.VariantFile("scored.vcf") as scored:
        if list(scored.header.samples) != [sample]:
            raise ValueError("GENMOD output changed the sample name")
        score_header = scored.header.copy()
        if ("RankResult" in score_header.info
                and score_header.info["RankResult"].description.split("|") != categories):
            raise ValueError("GENMOD RankResult categories differ from the effective model")
        ranks = {}
        for record in scored:
            if not record.id or record.id in ranks:
                raise ValueError("GENMOD returned a missing or duplicate allele ID")
            ranks[record.id] = (variant_key(record, sample), {key: record.info[key] for key in RANK_FIELDS})

    rows = []
    with pysam.VariantFile("annotations.vcf") as annotated:
        header = annotated.header.copy()
        csq_format = {}
        if "CSQ" in header.info:
            fields = header.info["CSQ"].description.rsplit("Format: ", 1)[-1].split("|")
            csq_format = {name: index for index, name in enumerate(fields)}
        for key in RANK_FIELDS:
            if key in score_header.info:
                info = score_header.info[key]
                header.info.add(key, info.number, info.type, info.description)

        with pysam.VariantFile("ranked.vcf.gz", "wz", header=header) as output:
            for record in annotated:
                if record.id not in ranks:
                    raise ValueError(f"GENMOD returned no score for {record.id}")
                key, values = ranks.pop(record.id)
                if key != variant_key(record, sample):
                    raise ValueError(f"GENMOD changed allele or genotype identity for {record.id}")
                for rule in info_rules:
                    coverage[rule["name"]] += observed(record, rule, csq_format)
                record.translate(header)
                for field, value in values.items():
                    record.info[field] = value
                score = float(str(string_value(values["RankScore"])).rsplit(":", 1)[-1])
                parts = str(string_value(values["RankResult"]))
                components = parts.split("|")
                if (len(components) != len(categories)
                        or not math.isclose(math.fsum(map(float, components)), score, rel_tol=0, abs_tol=1e-6)):
                    raise ValueError(f"GENMOD components do not sum to RankScore for {record.id}")
                rows.append((sample, record.contig, record.pos, record.id, record.info.get("SVTYPE"),
                             score, parts, *components))
                output.write(record)
        if ranks:
            raise ValueError("GENMOD produced scores for records absent from its input")

    pysam.tabix_index("ranked.vcf.gz", preset="vcf", force=True)
    rows.sort(key=lambda row: (-row[5], row[1], row[2], row[3]))
    with open("ranked.tsv", "w") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(("sample", "chrom", "pos", "id", "svtype", "rank_score", "rank_components",
                        *(f"category:{name}" for name in categories)))
        table.writerows(rows)

    with open("rank_coverage.tsv", "w", newline="") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(("category", "status", "rule", "field", "not_reported_score",
                        "with_value", "missing_value"))
        for rule in info_rules:
            field = rule["csq_key"] or rule["info_key"]
            prefix = "CSQ" if rule["csq_key"] else "INFO"
            count = coverage[rule["name"]]
            table.writerow((rule["category"], "enabled", rule["name"], f"{prefix}/{field}",
                            rule["not_reported"], count, len(rows) - count))
        for category in model["disabled_categories"]:
            table.writerow((category, "disabled", "", "", "", "", ""))

    provenance = {
        "query_sha256": query["sha256"], "model": model["label"],
        "effective_model_sha256": model["effective_sha256"], "scored_records": len(rows),
    }
    for option in ("annotsv_exclude_clinvar", "annotsv_exclude_clinvar_dbvar"):
        if model.get(option):
            provenance[option] = True
    Path("ranking.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    export(parser.parse_args().sample)
