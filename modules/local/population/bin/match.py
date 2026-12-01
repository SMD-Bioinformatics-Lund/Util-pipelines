#!/usr/bin/env python3
"""Use SVDB's best geometric match to recover each query's source allele token."""

import json
from pathlib import Path
import shutil
import subprocess
import sys


name = sys.argv[1]
manifest = json.loads((Path("source") / f"{name}.json").read_text())
query = Path("query.vcf")
destination = Path(f"{name}.matches.vcf")
with query.open() as stream:
    has_queries = any(not line.startswith("#") for line in stream)

if not has_queries or not manifest["preparation_counts"].get("alleles_prepared", 0):
    shutil.copyfile(query, destination)
else:
    command = [
        "svdb", "--query", "--db", "source/alleles.vcf.gz", "--query_vcf", str(query),
        "--in_occ", "POP_INDEX", "--in_frq", "POP_DUMMY", "--out_occ", "POP_MATCH_INDEX",
        "--out_frq", "POP_MATCH_DUMMY",
    ]
    for key, value in manifest["matching"].items():
        command.extend((f"--{key}", str(value)))
    with destination.open("w") as stream:
        subprocess.run(command, stdout=stream, check=True)
