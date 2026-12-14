#!/usr/bin/env python3
"""Prepare and describe one effective GENMOD rank model."""

import hashlib
import json
from pathlib import Path
import shutil

from configobj import ConfigObj
from genmod.score_variants import ConfigParser


STOCKHOLM_FREQUENCIES = {"gnomad_af", "colorsdb_af", "clinical_genomics_loqusFrq"}
LOQUSDB_LR = "clinical_genomics_loqusFrq"
HIFI_GNOMAD = ("POP_GNOMAD_LR_AOU_FREQ", "POP_GNOMAD_LR_HPRC_HGSVC_FREQ")
FREQUENCY_PANELS = {
    "hifi": (*HIFI_GNOMAD, LOQUSDB_LR),
    "hifi-aou": (HIFI_GNOMAD[0], LOQUSDB_LR),
    "stockholm": ("gnomad_af", "colorsdb_af", LOQUSDB_LR),
}
ALLELE_FREQUENCY_BINS = (
    ("common", -12, "0.02", "1.1"),
    ("intermediate", 1, "0.005", "0.02"),
    ("rare", 2, "0.0005", "0.005"),
    ("very_rare", 4, "0", "0.0005"),
)
CASE_FREQUENCY_BINS = (
    ("common", -12, "0.035", "1.1"),
    ("below_common", 6, "0", "0.035"),
)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def apply_frequency_panel(config, panel):
    if panel not in FREQUENCY_PANELS:
        raise ValueError(f"Unknown frequency_panel {panel!r}. Select {', '.join(FREQUENCY_PANELS)}")
    categories = config.get("Categories", {})
    if "allele_frequency" not in categories:
        raise ValueError("A frequency panel requires an allele_frequency category in the base model")
    categories["allele_frequency"]["category_aggregation"] = "min"
    for name in config.sections[:]:
        if config[name].get("category") == "allele_frequency":
            del config[name]
    for field in FREQUENCY_PANELS[panel]:
        bins = CASE_FREQUENCY_BINS if field == LOQUSDB_LR else ALLELE_FREQUENCY_BINS
        config[f"frequency_{field}"] = {
            "category": "allele_frequency", "field": "INFO", "info_key": field,
            "data_type": "float", "record_rule": "max", "separators": [","],
            "not_reported": {"score": "6"},
            **{name: {"score": str(score), "lower": low, "upper": high}
               for name, score, low, high in bins},
        }


def prepare(settings, resources):
    source = Path("source.ini")
    destination = Path("rank_model.ini")
    source_sha = checksum(source)
    if settings.get("sha256", source_sha) != source_sha:
        raise ValueError(f"{settings['label']} model checksum disagrees with the pinned preset")

    disabled = settings["disable_categories"]
    panel = settings.get("frequency_panel")
    config = ConfigObj(str(source), encoding="utf-8", interpolation=False, file_error=True)
    categories = config.get("Categories", {})
    unknown = set(disabled) - set(categories)
    if unknown:
        raise ValueError(f"Unknown categories for {settings['label']}: {', '.join(sorted(unknown))}. "
                         f"Available categories: {', '.join(categories)}")
    if panel:
        apply_frequency_panel(config, panel)
    for category in disabled:
        del categories[category]
    for name in config.sections[:]:
        if config[name].get("category") in disabled:
            del config[name]
    alternatives = {
        "annotsv_exclude_clinvar": "ACMG_class_no_clinvar",
        "annotsv_exclude_clinvar_dbvar": "ACMG_class_no_clinvar_dbvar",
    }
    selected = [key for key in alternatives if settings.get(key)]
    if len(selected) > 1:
        raise ValueError("Select only one filtered AnnotSV class per model")
    if selected:
        option = selected[0]
        rules = [config[name] for name in config.sections
                 if config[name].get("category") == "Annot_sv"
                 and config[name].get("field") == "INFO" and config[name].get("info_key") == "ACMG_class"]
        if not rules:
            raise ValueError(f"{option} requires an active Annot_sv rule using INFO/ACMG_class")
        for rule in rules:
            rule["info_key"] = alternatives[option]
    if panel or disabled or selected:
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

    population_fields = STOCKHOLM_FREQUENCIES | {
        key for key in info if key.startswith("POP_") and key.endswith("_FREQ")
    }
    missing = (info & population_fields) - set(resources["population_frequency_info"])
    if missing:
        raise ValueError(f"{settings['label']} needs configured population frequency fields "
                         f"{', '.join(sorted(missing))}")
    if pli and not resources["vep_pli"]:
        raise ValueError(f"{settings['label']} needs a vep_pli values table and a compatible pLI.pm plugin")
    if inheritance and not resources["genmod_reduced_penetrance"]:
        raise ValueError(f"{settings['label']} needs genmod_reduced_penetrance for inheritance evidence")

    manifest = {
        "label": settings["label"], "source": settings["source"], "preset": settings.get("preset"),
        "name": model.name, "version": model["Version"]["version"],
        "source_sha256": source_sha, "effective_sha256": checksum(destination),
        "frequency_panel": panel,
        "disabled_categories": disabled, "categories": list(model.categories),
        "rules": rules, "needs_pli": pli, "needs_inheritance": inheritance,
    }
    if selected:
        manifest[option] = True
    Path("model.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    inputs = json.loads(Path("settings.json").read_text())
    try:
        prepare(inputs["model"], inputs["resources"])
    except ValueError as error:
        raise SystemExit(str(error)) from error
