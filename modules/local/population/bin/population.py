#!/usr/bin/env python3
"""Prepare and attach independent population SV evidence using stable match IDs."""

import argparse
from collections import Counter
from contextlib import closing
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
import sys
from urllib.parse import quote

import pysam


SUPPORTED_TYPES = {"DEL", "INS", "DUP", "INV"}
LITERAL = re.compile(r"[ACGTN]+", re.IGNORECASE)
DEFAULT_MATCHING = {"overlap": 0.7, "bnd_distance": 2000, "ins_distance": 50,
                    "ins_svlen_ratio": 0.8, "ins_seq_similarity": 0.0}
STOCKHOLM_FREQUENCIES = {"gnomad_af": "allele_frequency", "colorsdb_af": "allele_frequency",
                         "clinical_genomics_loqusFrq": "case_frequency"}
STOCKHOLM_MATCHING = {"bnd_distance": 1000, "ins_distance": 100, "ins_svlen_ratio": 0.5}
INFO_FIELDS = {
    "STATUS": ("String", "Population match status"),
    "FREQ": ("Float", "Frequency of the selected source allele"),
    "COUNT": ("Integer", "Count of the selected source allele"),
    "ID": ("String", "Percent-encoded source record ID"),
    "ALLELE": ("Integer", "One-based ALT index of the selected source allele"),
}


def source_config(path):
    source = json.loads(path.read_text())
    allowed = {"id", "assembly", "version", "frequency_field", "count_field", "frequency_kind",
               "count_kind", "pass_only", "min_sv_size", "contigs", "matching", "frequency_info",
               "normalize_contigs", "contig_length_kind", "out_of_bounds", "source_path"}
    unknown = source.keys() - allowed
    if unknown:
        raise ValueError(f"Unknown population source keys: {', '.join(sorted(unknown))}")
    if source.get("assembly") != "GRCh38" or not isinstance(source.get("version"), str) or not source["version"].strip():
        raise ValueError("Population sources need assembly GRCh38 and a release or export version")

    field_kinds = {
        "frequency": {"allele_frequency", "case_frequency", "unknown"},
        "count": {"allele_count", "case_observations", "unknown"},
    }
    for metric, kinds in field_kinds.items():
        field, kind = f"{metric}_field", f"{metric}_kind"
        if field not in source or (source[field] is not None and
                                  (not isinstance(source[field], str) or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.]*", source[field]))):
            raise ValueError(f"Declare {field} as an INFO field name or null")
        if source.get(kind) not in kinds or (source[field] is None and source[kind] != "unknown"):
            raise ValueError(f"Specify a valid {kind}, using unknown for an omitted field")

    alias = source.get("frequency_info")
    if alias is not None:
        if (not isinstance(alias, str) or not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.]*", alias)
                or alias.startswith("POP_") or not source["frequency_field"]):
            raise ValueError("frequency_info needs a new VCF INFO name and a numeric frequency_field")
        kind = STOCKHOLM_FREQUENCIES.get(alias)
        if kind and source["frequency_kind"] != kind:
            raise ValueError(f"{alias} requires frequency_kind {kind}")

    source.setdefault("min_sv_size", 50)
    source.setdefault("pass_only", True)
    if type(source["min_sv_size"]) is not int or source["min_sv_size"] < 1 or type(source["pass_only"]) is not bool:
        raise ValueError("min_sv_size must be a positive integer and pass_only must be boolean")
    if type(source.get("normalize_contigs", False)) is not bool:
        raise ValueError("normalize_contigs must be boolean")
    if source.setdefault("contig_length_kind", "reference") not in ("reference", "observed_max"):
        raise ValueError("contig_length_kind must be reference or observed_max")
    if source.setdefault("out_of_bounds", "error") not in ("error", "exclude"):
        raise ValueError("out_of_bounds must be error or exclude")
    contigs = source.get("contigs")
    if contigs is not None and (not isinstance(contigs, list) or not contigs
                                or any(not isinstance(contig, str) or not contig for contig in contigs)
                                or len(set(contigs)) != len(contigs)):
        raise ValueError("contigs must be a nonempty unique list of names or null")

    overrides = source.get("matching", {})
    if not isinstance(overrides, dict) or overrides.keys() - DEFAULT_MATCHING.keys():
        raise ValueError("Unknown population matching option")
    matching = DEFAULT_MATCHING | (STOCKHOLM_MATCHING if alias in STOCKHOLM_FREQUENCIES else {}) | overrides
    for key, value in matching.items():
        valid = (type(value) is int and value >= 0 if key.endswith("distance")
                 else type(value) in (float, int) and 0 <= value <= 1)
        if not valid:
            raise ValueError(f"Invalid population matching setting: {key}")
    if matching["bnd_distance"] < matching["ins_distance"]:
        raise ValueError("bnd_distance must be at least ins_distance")
    return source | {"matching": matching}


def allele_value(record, field, allele):
    if field is None or field not in record.info:
        return None
    value = record.info[field]
    if not isinstance(value, tuple):
        return value
    if all(item is None for item in value):
        return None
    number = record.header.info[field].number
    alts = len(record.alts)
    if number == "R" and len(value) == alts + 1:
        return value[allele]
    if number in ("A", ".") and len(value) == alts:
        return value[allele - 1]
    if len(value) == 1 and number in (1, "."):
        return value[0]
    raise ValueError(f"Malformed allele-specific INFO/{field} at {record.contig}:{record.pos}")


def event(record, allele=1):
    """Build the same minimal comparison allele for queries and source records."""
    if "allele_type" in record.info and allele_value(record, "allele_type", allele) == "trv":
        return None
    alt = record.alts[allele - 1]
    if alt.startswith("<") and alt.endswith(">"):
        kind = alt[1:-1].split(":")[0]
        if kind not in SUPPORTED_TYPES:
            return None
        svlen = allele_value(record, "SVLEN", allele)
        length = abs(int(svlen)) if svlen is not None else (0 if kind == "INS" else record.stop - record.pos)
        end = record.pos if kind == "INS" else record.stop
        if kind != "INS" and end <= record.pos:
            end = record.pos + length
    elif LITERAL.fullmatch(record.ref) and LITERAL.fullmatch(alt):
        delta = len(alt) - len(record.ref)
        kind, length = ("INS" if delta > 0 else "DEL"), abs(delta)
        end = record.pos if kind == "INS" else record.pos + len(record.ref) - 1
    else:
        return None
    return (kind, length, end, alt) if length > 0 else None


def comparison_header(contigs):
    header = pysam.VariantHeader()
    for chrom, length in contigs.items():
        header.contigs.add(chrom, length=length)
    header.info.add("SVTYPE", 1, "String", "Comparison SV type")
    header.info.add("SVLEN", 1, "Integer", "Comparison allele length")
    header.info.add("END", 1, "Integer", "Comparison end coordinate")
    return header


def comparison_record(header, record, item, token, chrom):
    kind, length, end, alt = item
    row = header.new_record(contig=chrom, start=record.start, stop=end,
                            id=str(token), alleles=(record.ref, alt))
    row.info["SVTYPE"] = kind
    row.info["SVLEN"] = -length if kind == "DEL" else length
    return row


def prepare_source(config):
    source = source_config(config)
    name = source["id"]
    directory = Path(name)
    directory.mkdir()
    with Path("reference.fa.fai").open() as index:
        reference = {row[0]: int(row[1]) for row in (line.split("\t") for line in index)}
    snapshot = Path("snapshot.vcf")
    before = snapshot.stat()
    with snapshot.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()

    counts = Counter()
    first_out_of_bounds = None
    # Stream the snapshot sequentially. Population preparation does not use a tabix index.
    with snapshot.open("rb") as stream, pysam.VariantFile(stream) as vcf:
        vcf.subset_samples([])
        if source.get("normalize_contigs"):
            from contig_aliases import match_contigs, vcf_contigs

            source_contigs = list(vcf.header.contigs) or vcf_contigs(snapshot)
            contig_map = match_contigs(source_contigs, reference)
        else:
            contig_map = {chrom: chrom for chrom in vcf.header.contigs if chrom in reference}
        shared = list(contig_map.values())
        contigs = source.get("contigs") or shared
        if not contigs or set(contigs) - set(shared):
            raise ValueError(f"{name} must declare contigs shared with the reference FASTA")
        contig_map = {source_chrom: chrom for source_chrom, chrom in contig_map.items() if chrom in contigs}
        for source_chrom, chrom in contig_map.items():
            if source_chrom not in vcf.header.contigs:
                continue
            declared = vcf.header.contigs[source_chrom].length
            ref_length = reference[chrom]
            if declared in (None, ref_length):
                continue
            # LoqusDB exports use the last observed position as the contig length.
            if source["contig_length_kind"] == "observed_max" and 0 <= declared < ref_length:
                continue
            raise ValueError(f"{name} VCF {source_chrom} length={declared} ({source['contig_length_kind']}) "
                             f"disagrees with reference FASTA {chrom} length={ref_length}. "
                             "Check the export assembly and the calling FASTA.")
        for field in (source["frequency_field"], source["count_field"]):
            if field and (field not in vcf.header.info or vcf.header.info[field].type not in ("Integer", "Float")
                          or vcf.header.info[field].number not in (1, "A", "R")):
                raise ValueError(f"{name} INFO/{field} must be numeric with Number 1, A or R")

        header = comparison_header({chrom: reference[chrom] for chrom in contigs})
        header.info.add("POP_INDEX", 1, "Integer", "Positive source allele lookup ID")
        header.info.add("POP_DUMMY", 1, "Float", "SVDB frequency transport field")
        with (closing(sqlite3.connect(directory / "lookup.sqlite")) as db, db,
              pysam.VariantFile(str(directory / "alleles.vcf.gz"), "wz", header=header) as output):
            db.execute("CREATE TABLE alleles (token INTEGER PRIMARY KEY, id TEXT, allele INTEGER, freq REAL, count INTEGER)")
            for ordinal, record in enumerate(vcf, 1):
                counts["records_read"] += 1
                chrom = contig_map.get(record.contig)
                if not chrom or (source["pass_only"] and set(record.filter) - {"PASS", "."}):
                    counts["records_excluded"] += 1
                    continue
                for allele in range(1, len(record.alts or ()) + 1):
                    item = event(record, allele)
                    if item is None or item[1] < source["min_sv_size"]:
                        counts["alleles_excluded"] += 1
                        continue
                    if not 1 <= record.pos <= item[2] <= reference[chrom]:
                        problem = (f"{name} comparison allele {record.contig}:{record.pos}-{item[2]} "
                                   f"lies outside reference FASTA {chrom} length={reference[chrom]}")
                        if source["out_of_bounds"] == "error":
                            raise ValueError(problem)
                        first_out_of_bounds = first_out_of_bounds or problem
                        counts["alleles_out_of_bounds"] += 1
                        counts["alleles_excluded"] += 1
                        continue
                    freq = allele_value(record, source["frequency_field"], allele)
                    count = allele_value(record, source["count_field"], allele)
                    if freq is not None and not 0 <= freq <= 1:
                        raise ValueError(f"Invalid frequency in {name} at {record.contig}:{record.pos}")
                    if count is not None and (not math.isfinite(count) or not 0 <= count <= 2_147_483_647 or int(count) != count):
                        raise ValueError(f"Invalid count in {name} at {record.contig}:{record.pos}")
                    counts["alleles_prepared"] += 1
                    token = counts["alleles_prepared"]
                    row = comparison_record(header, record, item, token, chrom)
                    row.info["POP_INDEX"], row.info["POP_DUMMY"] = token, 0.0
                    output.write(row)
                    db.execute("INSERT INTO alleles VALUES (?, ?, ?, ?, ?)",
                               (token, record.id or f"record_{ordinal}", allele, freq, count))

    after = snapshot.stat()
    if (before.st_ino, before.st_size, before.st_mtime_ns) != (after.st_ino, after.st_size, after.st_mtime_ns):
        raise ValueError(f"{name} changed while preparing the population snapshot")
    if first_out_of_bounds:
        rejected = counts["alleles_out_of_bounds"]
        if not counts["alleles_prepared"]:
            raise ValueError(f"{name} has no usable comparison alleles after excluding "
                             f"{rejected} out of bounds. {first_out_of_bounds}")
        print(f"WARNING: {name} excluded {rejected} out-of-bounds comparison alleles. "
              f"First: {first_out_of_bounds}", file=sys.stderr)
    manifest = source | {"contigs": contigs, "source_sha256": checksum, "preparation_counts": dict(counts)}
    (directory / f"{name}.json").write_text(json.dumps(manifest, indent=2) + "\n")


def prepare_query():
    with pysam.VariantFile("annotations.vcf") as source:
        header = comparison_header({chrom: item.length for chrom, item in source.header.contigs.items()})
        with pysam.VariantFile("query.vcf", "w", header=header) as query:
            for index, record in enumerate(source, 1):
                item = event(record) if len(record.alts or ()) == 1 else None
                if item is not None:
                    query.write(comparison_record(header, record, item, index, record.contig))


def match_indices(path, expected):
    matches = {}
    with pysam.VariantFile(str(path)) as vcf:
        for row in vcf:
            index = int(row.id)
            if index not in expected or index in matches:
                raise ValueError(f"SVDB returned an unexpected or duplicate query ID for {path.name}")
            matches[index] = row.info["POP_MATCH_INDEX"] if "POP_MATCH_INDEX" in row.info else None
    if matches.keys() != expected:
        raise ValueError(f"SVDB dropped population query records for {path.name}")
    return matches


def source_value(item, chrom, source, token, db):
    if item is None:
        return {"STATUS": "unsupported_variant"}
    if chrom not in source["contigs"]:
        return {"STATUS": "outside_source_contigs"}
    if item[1] < source["min_sv_size"]:
        return {"STATUS": "below_source_min_size"}
    if token is None:
        return {"STATUS": "queried_no_match"}
    values = db.execute("SELECT id, allele, freq, count FROM alleles WHERE token = ?", (token,)).fetchone()
    if values is None:
        raise ValueError(f"SVDB returned an unknown allele index for {source['id']}")
    identifier, allele, frequency, count = values
    return {"STATUS": "matched", "ID": identifier, "ALLELE": allele, "FREQ": frequency, "COUNT": count}


def apply_annotations():
    with pysam.VariantFile("annotations.vcf") as vcf:
        header = vcf.header.copy()
        records = list(vcf)
    events = [event(record) if len(record.alts or ()) == 1 else None for record in records]
    expected = {index for index, item in enumerate(events, 1) if item is not None}
    sources = []
    for directory in sorted(Path("sources").iterdir()):
        name = directory.name
        source = json.loads((directory / f"{name}.json").read_text())
        matches = match_indices(Path("matches") / f"{name}.matches.vcf", expected)
        for field, (kind, description) in INFO_FIELDS.items():
            definition = {"FREQ": source["frequency_kind"], "COUNT": source["count_kind"]}.get(field, name)
            header.info.add(f"POP_{name}_{field}", 1, kind, f"{description} ({definition})")
        alias = source.get("frequency_info")
        if alias:
            if alias in header.info:
                raise ValueError(f"Population source {name} would overwrite INFO/{alias}")
            header.info.add(alias, 1, "Float", f"{source['frequency_kind']} from {name}")
        sources.append((source, matches, directory / "lookup.sqlite"))

    with (pysam.VariantFile("population.vcf", "w", header=header) as output,
          open("population.tsv", "w", newline="") as stream):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "pos", "id", "source", "version", "frequency_kind", "count_kind",
                         "status", "frequency", "count", "source_id", "source_allele"])
        for record in records:
            record.translate(header)
        for source, matches, lookup in sources:
            name = source["id"]
            alias = source.get("frequency_info")
            with closing(sqlite3.connect(f"file:{lookup}?mode=ro", uri=True)) as db:
                for index, (record, item) in enumerate(zip(records, events), 1):
                    evidence = source_value(item, record.contig, source, matches.get(index), db)
                    for field, value in evidence.items():
                        if value is not None:
                            record.info[f"POP_{name}_{field}"] = quote(value, safe="._-") if field == "ID" else value
                    if alias and evidence.get("FREQ") is not None:
                        record.info[alias] = evidence["FREQ"]
                    writer.writerow([record.contig, record.pos, record.id, name, source["version"],
                                     source["frequency_kind"], source["count_kind"], evidence["STATUS"],
                                     *(evidence.get(field) for field in ("FREQ", "COUNT", "ID", "ALLELE"))])
        for record in records:
            output.write(record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    source = commands.add_parser("prepare-source")
    source.add_argument("--config", type=Path, required=True)
    commands.add_parser("prepare-query")
    commands.add_parser("apply")
    args = parser.parse_args()
    if args.command == "prepare-source":
        prepare_source(args.config)
    elif args.command == "prepare-query":
        prepare_query()
    else:
        apply_annotations()
