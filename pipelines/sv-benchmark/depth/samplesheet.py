"""Read downsampled BAMs in the sv-call and downsample CSV formats."""

import re
from decimal import Decimal
from sv_csv import read_csv


LIBRARIES = {"lr": "HiFi", "lrhmw": "HiFi HMW", "sr": "Short reads"}
ALIASES = {"hifi": "lr", "shortread": "sr", **{key: key for key in LIBRARIES}}
TYPE = re.compile(r"(?:^|_)(lrhmw|lr|sr|hifi|shortread)(?=_|$)", re.I)
DEPTH = re.compile(r"(?:^|_)(?:(\d+(?:[.p]\d+)?)x|depth-(\d+(?:[.p]\d+)?))(?=_|$)", re.I)
SEED = re.compile(r"(?:^|_)seed-?(\d+)(?=_|$)", re.I)


def depth(value):
    if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value) or Decimal(value) <= 0:
        raise ValueError(f"Expected a positive depth, got {value!r}")
    return format(Decimal(value).normalize(), "f")


def library_type(row, selected):
    hints = [row.get("technology"), row.get("type")]
    matches = TYPE.findall(row["label"])
    if matches:
        hints.append(matches[-1])
    kinds = {ALIASES.get(h.lower()) for h in hints if h}
    if None in kinds or ("sr" in kinds and len(kinds) > 1):
        raise ValueError("Conflicting or unknown technology or type")
    if "lrhmw" in kinds:
        return "lrhmw"
    if kinds:
        return kinds.pop()
    if len(selected) == 1:
        return next(iter(selected))
    raise ValueError("Cannot infer technology. Supply a type column or select one library with --types")


def measurement(row, coverage):
    """Reconcile the legacy 20x_seed37 and Nextflow depth-20_seed-37 labels."""
    targets, seeds, achieved = set(), set(), set()
    for data in (row, coverage):
        if data.get("mode") and data["mode"] != "depth":
            raise ValueError("Expected depth-based downsampling")
        for key in ("depth_x", "depth", "requested"):
            if data.get(key):
                targets.add(depth(data[key].lower().rstrip("x")))
        for key in ("achieved_depth_x", "achieved_depth"):
            if data.get(key):
                achieved.add(depth(data[key]))
        if data.get("seed"):
            seeds.add(int(data["seed"]))
    for old, new in DEPTH.findall(row["label"]):
        targets.add(depth((old or new).lower().replace("p", ".")))
    seeds.update(map(int, SEED.findall(row["label"])))
    if not targets:
        raise ValueError("Cannot infer depth. Use a depth_x column, a depth label or --coverage-csv")
    if len(targets) > 1 or len(seeds) > 1 or len(achieved) > 1:
        raise ValueError("Conflicting depth or seed in the label, samplesheet or coverage CSV")
    return dict(depth_x=targets.pop(), achieved_depth_x=next(iter(achieved), ""),
                seed=next(iter(seeds), ""))


def ready_sheet(path, depths, types, seed, sex, coverage_path):
    """Return one row per selected label, keeping HiFi HMW distinct in reports."""
    selected = {ALIASES.get(t.strip().lower()) for t in types.split(",")} if types else set()
    if None in selected:
        raise ValueError("--types accepts lr,lrhmw,sr")
    coverage = {}
    if coverage_path:
        for row in read_csv(coverage_path, ("label",)):
            if not row["label"] or row["label"] in coverage:
                raise ValueError(f"Expected unique, nonempty labels in {coverage_path}")
            coverage[row["label"]] = row

    rows = []
    labels = set()
    for number, row in enumerate(read_csv(path, ("sample", "label", "bam")), 2):
        label = row["label"]
        try:
            kind = library_type(row, selected)
            if selected and kind not in selected:
                continue
            info = measurement(row, coverage.get(label, {}))
            if depths and info["depth_x"] not in depths:
                continue
            if seed is not None and info["seed"] != seed:
                continue
            if coverage_path and label not in coverage:
                raise ValueError("Label missing from the coverage CSV")
            if label in labels or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,254}", label):
                raise ValueError("Invalid or duplicate label")
            labels.add(label)
            rows.append(dict(sample=row["sample"], label=label, type=kind, bam=path.parent / row["bam"],
                             platform=row.get("platform", ""), sex=row.get("sex") or sex, **info))
        except ValueError as exc:
            raise ValueError(f"{path}:{number} {exc}") from exc
    if not rows:
        raise ValueError("No BAMs matched the samplesheet filters")
    for requested, field in ((depths, "depth_x"), (selected, "type")):
        missing = set(requested) - {row[field] for row in rows}
        if missing:
            raise ValueError(f"No matching {field} for {', '.join(sorted(missing))}")
    return rows
