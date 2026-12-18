"""Resolve the Hopper OLWGS WGS profile (olwgs b2fd56b) without importing its site config."""

import argparse
import csv
import json
from pathlib import Path
import sys

from sv_csv import read_csv


ROOT = Path("/fs1/resources/ref/hg38")
REGISTRY = ROOT / "gatk_cnv/cnvref/wgs_gatk_ref_meta.csv"
DICTIONARY = ROOT / "fasta/GCA_000001405.15_GRCh38_no_alt_analysis_set_nochr.dict"
IMAGE = Path("/fs1/resources/containers/gatk_4.1.9.0.sif")
PLATFORMS = ("illumina", "illuminax")
SEX = {"M": "M", "F": "F", "1": "M", "2": "F"}


def selection(rows, platform):
    """One shared reference for all depths in a short-read panel."""
    if not platform and not all(row.get("platform") for row in rows):
        raise ValueError("Supply platform on every selected short-read CSV row or specify the short-read platform")
    platforms = {row["platform"].lower() for row in rows if row.get("platform")}
    if platform:
        platforms.add(platform.lower())
    if len(platforms) != 1 or not platforms.issubset(PLATFORMS):
        raise ValueError("Choose one OLWGS platform (illumina or illuminax) matching the SR rows")
    sexes = {SEX.get(row["sex"].upper()) for row in rows}
    if None in sexes or len(sexes) != 1:
        raise ValueError("OLWGS needs one sex (M/1 or F/2) for the short-read panel")
    return platforms.pop(), sexes.pop()


def resource(csv_path, value):
    if not value:
        raise ValueError(f"Empty OLWGS resource in {csv_path}")
    return (csv_path.parent / value).absolute()


def resolve(registry, dictionary, image, platform, sex, dry_run=False):
    """Resolve the selected metadata row and its nested shard list only."""
    registry = registry.absolute()
    if dry_run and registry == REGISTRY and not registry.is_file():
        print("Hopper registry unavailable here. Model paths will be checked on the cluster.")
        return None, []
    rows = read_csv(registry, ("platform", "sex", "intervals", "ploidy_model", "ref_folders"))
    matches = [r for r in rows if r["platform"].lower() == platform and SEX.get(r["sex"].upper()) == sex]
    if len(matches) != 1:
        raise ValueError(f"Expected one OLWGS row for {platform}/{sex} in {registry}, found {len(matches)}")
    row = matches[0]
    intervals = resource(registry, row["intervals"])
    ploidy = resource(registry, row["ploidy_model"])
    folders = resource(registry, row["ref_folders"])
    parts = read_csv(folders, ("i", "refpart"))
    ids = {part["i"] for part in parts}
    shards = [resource(folders, part["refpart"]) for part in parts]
    if not parts or "" in ids or len(ids) != len(parts) or len({p.resolve() for p in shards}) != len(parts):
        raise ValueError(f"Expected nonempty, unique i and refpart values in {folders}")
    files = [registry, folders, dictionary.absolute(), image.absolute(), intervals,
             *(p / "interval_list.tsv" for p in [ploidy, *shards])]
    for path in files:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing or empty OLWGS gCNV resource {path}")
    settings = dict(platform=platform, sex=sex, registry=str(registry), ref_folders=str(folders),
                    intervals=str(intervals), ploidy_model=str(ploidy), model_shards=list(map(str, shards)),
                    sequence_dictionary=str(dictionary.absolute()), image=str(image.absolute()))
    return settings, files


def main():
    """Resolve the same resources for a standalone Nextflow sv-call launch."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", required=True, type=json.loads,
                        help="JSON array with the distinct platform and sex values from short-read rows")
    parser.add_argument("--sr-platform", choices=PLATFORMS, type=str.lower)
    parser.add_argument("--olwgs-ref-csv", type=Path, default=REGISTRY)
    parser.add_argument("--olwgs-dict", type=Path, default=DICTIONARY)
    parser.add_argument("--olwgs-image", type=Path, default=IMAGE)
    args = parser.parse_args()
    platform, sex = selection(args.rows, args.sr_platform)
    settings, _ = resolve(args.olwgs_ref_csv, args.olwgs_dict, args.olwgs_image, platform, sex)
    print(json.dumps(settings))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        sys.exit(f"OLWGS gCNV: {exc}")
