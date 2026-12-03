#!/usr/bin/env python3
"""Prepare and describe one effective GENMOD rank model."""

import hashlib
import json
from pathlib import Path
import shutil

from configobj import ConfigObj
from genmod.score_variants import ConfigParser


STOCKHOLM_FREQUENCIES = {"gnomad_af", "colorsdb_af", "clinical_genomics_loqusFrq"}


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(settings, resources):
    source = Path("source.ini")
    destination = Path("rank_model.ini")
    source_sha = checksum(source)
    if settings.get("sha256", source_sha) != source_sha:
        raise ValueError(f"{settings['label']} model checksum disagrees with the pinned preset")

    disabled = settings["disable_categories"]
    config = ConfigObj(str(source), encoding="utf-8", interpolation=False, file_error=True)
    categories = config.get("Categories", {})
    unknown = set(disabled) - set(categories)
    if unknown:
        raise ValueError(f"Unknown categories for {settings['label']}: {', '.join(sorted(unknown))}. "
                         f"Available categories: {', '.join(categories)}")
    if disabled:
        for category in disabled:
            del categories[category]
        for name in list(config.sections):
            if name not in ("Version", "Categories") and config[name].get("category") in disabled:
                del config[name]
        with destination.open("wb") as stream:
            config.write(stream)
    else:
        shutil.copyfile(source, destination)

    model = ConfigParser(str(destination))
    if not model.plugins:
        raise ValueError("Select at least one active scoring rule")
    if any(any(char in category for char in "|\t\r\n") for category in model.categories):
        raise ValueError("Category names must fit in the GENMOD RankResult header")

    rules = []
    for name, plugin in model.plugins.items():
        section = model[name]
        rules.append({
            "name": name, "category": section["category"], "field": plugin.field,
            "info_key": plugin.info_key, "csq_key": plugin.csq_key,
            "not_reported": section.get("not_reported", {}).get("score"),
        })
    info = {rule["info_key"] for rule in rules if rule["field"] == "INFO"}
    csq = {rule["csq_key"] for rule in rules if rule["info_key"] == "CSQ"}
    pli = "most_severe_pli" in info or "pLI_gene_value" in csq
    inheritance = bool(info & {"GeneticModels", "ModelScore"})

    missing = (info & STOCKHOLM_FREQUENCIES) - set(resources["population_frequency_info"])
    if missing:
        raise ValueError(f"{settings['label']} needs population_sources with frequency_info for "
                         f"{', '.join(sorted(missing))}")
    if pli and not resources["vep_pli"]:
        raise ValueError(f"{settings['label']} needs a vep_pli values table and a compatible pLI.pm plugin")
    if inheritance and not resources["genmod_reduced_penetrance"]:
        raise ValueError(f"{settings['label']} needs genmod_reduced_penetrance for inheritance evidence")

    manifest = {
        "label": settings["label"], "source": settings["source"], "preset": settings.get("preset"),
        "name": model.name, "version": model["Version"]["version"],
        "source_sha256": source_sha, "effective_sha256": checksum(destination),
        "disabled_categories": disabled, "categories": list(model.categories),
        "rules": rules, "needs_pli": pli, "needs_inheritance": inheritance,
    }
    Path("model.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    inputs = json.loads(Path("settings.json").read_text())
    try:
        prepare(inputs["model"], inputs["resources"])
    except ValueError as error:
        raise SystemExit(str(error)) from error
