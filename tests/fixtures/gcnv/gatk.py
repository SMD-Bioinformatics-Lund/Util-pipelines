#!/usr/bin/env python3
"""Stand-in for GATK in the two-shard OLWGS tests."""

import os
from pathlib import Path
import sys
import time


def values(option):
    return [sys.argv[i+1] for i, arg in enumerate(sys.argv) if arg == option]


def value(option):
    return values(option)[0]


tool = sys.argv[3]
if tool == "CollectReadCounts":
    assert "chrX\t1\t100" in Path(value("-L")).read_text()
    depth = Path(value("-I")).read_text()
    Path(value("-O")).write_text(Path("reference.dict").read_text() +
        "@RG\tID:GATK\tSM:HG002\nCONTIG\tSTART\tEND\tCOUNT\n"
        f"chr1\t1\t100\t{depth}\nchrX\t1\t100\t5\nchrY\t1\t100\t4\n")
elif tool == "DetermineGermlineContigPloidy":
    counts = Path(value("--input")).read_text()
    assert "\nX\t1\t100\t5\n" in counts and "chrX" not in counts
    assert "SN:Y\tLN:500\n@RG\tID:GATK\tSM:HG002\n" in counts
    ploidy = Path(value("--output")) / (value("--output-prefix") + "-calls")
    (ploidy / "SAMPLE_0").mkdir(parents=True)
    (ploidy / "counts").write_text(counts)
    (ploidy / "SAMPLE_0/contig_ploidy.tsv").write_text("CONTIG\tPLOIDY\n1\t2\nX\t1\nY\t1\n")
elif tool == "GermlineCNVCaller":
    assert value("--run-mode") == "CASE"
    counts = Path(value("--input")).read_text()
    assert counts == (Path(value("--contig-ploidy-calls")) / "counts").read_text()
    model = Path(value("--model")).resolve().name
    calls = Path(value("--output")) / (value("--output-prefix") + "-calls")
    calls.mkdir()
    (calls / "marker").write_text(model + counts)
    # Both tasks for this BAM must overlap. Make the first model finish last.
    if "SHARD_BARRIER" in os.environ:
        barrier = Path(os.environ["SHARD_BARRIER"])
        key = Path(value("--input")).resolve().parent.name
        (barrier / f"{key}-{model}").touch()
        for _ in range(200):
            if all((barrier / f"{key}-{other}").exists() for other in ("a", "b")):
                break
            time.sleep(0.05)
        else:
            raise RuntimeError("The other shard did not run")
        if model == "b":
            time.sleep(0.3)
elif tool == "PostprocessGermlineCNVCalls":
    counts = (Path(value("--contig-ploidy-calls")) / "counts").read_text()
    models = [Path(p).resolve().name for p in values("--model-shard-path")]
    assert models == ["b", "a"]
    assert [(Path(p) / "marker").read_text() for p in values("--calls-shard-path")] == [m + counts for m in models]
    assert values("--allosomal-contig") == ["X", "Y"]
    depth = counts.split("\n1\t1\t100\t")[1].splitlines()[0]
    Path(value("--output-genotyped-segments")).write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=X,length=900>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        f"X\t1\td{depth}\tN\t<DEL>,<DUP>\t.\tPASS\tEND=100\tGT:CN\t1:0\n")
else:
    raise AssertionError(tool)
