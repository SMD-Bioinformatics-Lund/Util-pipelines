#!/usr/bin/env python3
"""Match conventional chromosome names between GRCh38 SV resources."""

import argparse
from collections import defaultdict
import gzip
from itertools import chain
from pathlib import Path
import re
import sys


CONTIG = re.compile(r"^##contig=<ID=([^,>]+)")


def canonical(name):
    name = name.removeprefix("chr")
    return "MT" if name in ("M", "MT") else name


def match_contigs(sources, targets):
    targets = set(targets)
    aliases = defaultdict(list)
    for name in targets:
        aliases[canonical(name)].append(name)

    mapping = {}
    seen = set()
    for name in sources:
        matches = [name] if name in targets else aliases[canonical(name)]
        if not matches:
            continue
        if len(matches) != 1 or matches[0] in seen:
            raise ValueError(f"Ambiguous chromosome alias for {name}")
        mapping[name] = matches[0]
        seen.add(matches[0])
    return mapping


def open_vcf(path):
    with path.open("rb") as probe:
        compressed = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    return opener(path, "rt", encoding="utf-8")


def vcf_contigs(path):
    names = []
    with open_vcf(path) as source:
        for line in source:
            if line.startswith("#"):
                declaration = CONTIG.match(line)
                if declaration:
                    names.append(declaration[1])
            else:
                # Some SVDB exports omit contig declarations.
                return names or list(dict.fromkeys(row.split("\t", 1)[0] for row in chain((line,), source)))
    return names


def align_query(query, database, output):
    mapping = match_contigs(vcf_contigs(query), vcf_contigs(database))
    with open_vcf(query) as source:
        for line in source:
            declaration = CONTIG.match(line)
            if declaration and declaration[1] in mapping:
                start, end = declaration.span(1)
                line = line[:start] + mapping[declaration[1]] + line[end:]
            elif not line.startswith("#"):
                chrom, rest = line.split("\t", 1)
                line = mapping.get(chrom, chrom) + "\t" + rest
            output.write(line)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("query", type=Path)
    parser.add_argument("database", type=Path)
    args = parser.parse_args()
    align_query(args.query, args.database, sys.stdout)
