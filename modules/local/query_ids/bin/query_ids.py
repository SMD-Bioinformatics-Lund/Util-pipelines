#!/usr/bin/env python3
"""Assign stable IDs to records of a frozen VCF before tool-specific processing."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path


def open_vcf(path):
    with path.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    return opener(path, "rt", encoding="utf-8", newline="")


def normalized_lines(path):
    """Yield unchanged header lines and records with their old and new IDs."""
    with open_vcf(path) as source:
        counts = Counter(line.split("\t", 3)[2] for line in source if not line.startswith("#"))
    reserved = {alias for identifier in counts for alias in identifier.split(";")}

    number = 0
    with open_vcf(path) as source:
        for line in source:
            if line.startswith("#"):
                yield line, None
                continue
            number += 1
            chrom, pos, original_id, remainder = line.split("\t", 3)
            identifier = original_id
            if original_id in ("", ".") or counts[original_id] > 1:
                identifier = f"ANN_{number}"
                while identifier in reserved:
                    identifier += "_"
                reserved.add(identifier)
                line = "\t".join((chrom, pos, identifier, remainder))
            yield line, (number, original_id, identifier)


def prepare(path):
    digest = hashlib.sha256()
    records = assigned = 0
    with (open("query.ids.vcf", "wb") as vcf,
          open("query_ids.tsv", "w", encoding="utf-8", newline="") as mapping):
        table = csv.writer(mapping, delimiter="\t", lineterminator="\n")
        table.writerow(("input_record", "original_id", "id"))
        for line, identity in normalized_lines(path):
            encoded = line.encode("utf-8")
            digest.update(encoded)
            vcf.write(encoded)
            if identity is not None:
                records, original, identifier = identity
                assigned += original != identifier
                table.writerow(identity)
    identity = {"sha256": digest.hexdigest(), "records": records, "ids_assigned": assigned}
    Path("query_identity.json").write_text(json.dumps(identity, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf", type=Path)
    prepare(parser.parse_args().vcf)
