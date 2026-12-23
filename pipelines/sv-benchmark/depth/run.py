"""Benchmark one donor's HiFi and/or short-read BAMs across sequencing depths."""

import argparse
import csv
import io
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
from decimal import Decimal

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "bin"))

import olwgs_gcnv as olwgs
from metrics import MERGES, MIN_BP, MAX_BP, SLIDE_BINS, read_bed, reports
from samplesheet import LIBRARIES, depth, read_csv, ready_sheet


TECH = {"lr": "hifi", "sr": "shortread"}
SUPPORTED = {"lr": ("sawfish", "sniffles2"), "sr": ("manta", "tiddit", "gatk")}


def arguments():
    parser = argparse.ArgumentParser(prog="sv-depth.slurm.sh", description=__doc__, allow_abbrev=False)
    parser.add_argument("--outdir", type=Path, required=True, help="Fresh output directory")
    parser.add_argument("--samplesheet", "--input", type=Path, help="Existing sv-call CSV of downsampled BAMs")
    parser.add_argument("--coverage-csv", type=Path, help="Downsampling measurements joined by label")
    parser.add_argument("--types", help="Select CSV libraries, e.g. lr or lr,lrhmw,sr (default all)")
    parser.add_argument("--depths", help="Target coverage, e.g. 20,25,30 (default all depths for CSV)")
    parser.add_argument("--seed", type=int, help="Downsampling seed (default 37), or select a seed in a CSV")
    parser.add_argument("--sex", choices=("M", "F"), default="M",
                        help="Sawfish copy number and OLWGS model selection when CSV sex is absent (default M)")
    for key, names in SUPPORTED.items():
        group = parser.add_argument_group(TECH[key])
        inputs = group.add_mutually_exclusive_group()
        inputs.add_argument(f"--{key}-bam", type=Path, help="Source BAM to downsample")
        inputs.add_argument(f"--{key}-ready", action="append", metavar="BAM",
                            help="Existing BAM pattern with {depth}, or repeat DEPTH=PATH")
        group.add_argument(f"--{key}-sample", help="BAM read-group SM (default HG002)")
        group.add_argument(f"--{key}-callers",
                           help=f"Ordered subset of {','.join(names)} (default all in this order)")
        group.add_argument(f"--{key}-merge", choices=("none", *MERGES, "both"),
                           help="Default svdb for multiple callers, none for a single caller")
    parser.add_argument("--merged-only", action="store_true", help="Skip individual benchmarks")
    parser.add_argument("--refine", action="store_true",
                        help="Run Truvari refinement and report bench and refine scores where available")
    group = parser.add_argument_group("OLWGS WGS gCNV references")
    group.add_argument("--sr-platform", choices=olwgs.PLATFORMS, type=str.lower,
                       help="Select OLWGS models for NovaSeq 6000 (illumina) or NovaSeq X (illuminax)")
    group.add_argument("--olwgs-ref-csv", type=Path, help="Override the Hopper WGS GATK metadata CSV")
    group.add_argument("--olwgs-dict", type=Path, help="Override the OLWGS model sequence dictionary")
    group.add_argument("--olwgs-image", type=Path, help="Override the Hopper GATK Singularity image")
    group = parser.add_argument_group("Reporting")
    group.add_argument("--by-length", action="store_true", help="Add the five notebook length bins")
    group.add_argument("--length-bins", help="Bin starts in bp, e.g. 50,100,500,1000 (enables lengths)")
    group.add_argument("--gene-bed", action="append", default=[], metavar="NAME=PATH",
                       help="Add inside/outside scores for a BED track. Repeat for more tracks")
    group.add_argument("--report-only", type=Path, metavar="RUN",
                       help="Rebuild tables from a saved run. Add --refine to include saved refined scores")
    group = parser.add_argument_group(
        "Execution",
        "SV calling keeps Nextflow's queue size by default. To cap queued and running Slurm tasks at six, "
        "use UTIL_PIPELINES_MAX_JOBS=6 sbatch.")
    group.add_argument("--dry-run", action="store_true", help="Print the plan without writing or submitting")
    group.add_argument("--resume", action="store_true", help="Restart the same run with Nextflow -resume")
    group.add_argument("--profile", default="slurm,singularity")
    group.add_argument("--pipelines-dir", type=Path,
                       default=os.environ.get("UTIL_PIPELINES_DIR") or REPO)
    group.add_argument("--work-dir", type=Path, default=os.environ.get("NXF_WORK"))
    group.add_argument("--config", type=Path, action="append", default=[], help="Shared Nextflow config")
    group.add_argument("--call-config", type=Path, help="Extra Nextflow config for sv-call")
    group.add_argument("--merge-config", type=Path, help="Extra Nextflow config only for sv-merge")
    group.add_argument("--fasta", type=Path, help="Uncompressed reference with adjacent .fai")
    group.add_argument("--truth-vcf", type=Path, help="Override the HG002 truth set with a matching pair")
    group.add_argument("--truth-bed", type=Path, help="Confident regions for --truth-vcf")
    return parser.parse_args()


def ready_paths(values, depths):
    if len(values) == 1 and not re.match(r"^\d+(?:\.\d+)?=", values[0]):
        paths = {d: Path(values[0].replace("{depth}", d)).absolute() for d in depths}
    else:
        paths = {}
        for value in values:
            target, sep, path = value.partition("=")
            if not sep or depth(target) in paths:
                raise ValueError("Use one DEPTH=PATH per requested depth")
            paths[depth(target)] = Path(path).absolute()
    if set(paths) != set(depths) or len({p.resolve() for p in paths.values()}) != len(depths):
        raise ValueError("Provide a distinct ready BAM for every --depths value using {depth} or DEPTH=PATH")
    return paths


def panels(args):
    if args.seed is not None and not 0 <= args.seed <= 2147483647:
        raise ValueError("Provide a seed in 0–2147483647")
    depths = [depth(item.strip()) for item in args.depths.split(",")] if args.depths else []
    if len(set(depths)) != len(depths):
        raise ValueError("Duplicate depths")
    sheet_rows = []
    if args.samplesheet:
        if args.lr_bam or args.sr_bam or args.lr_ready or args.sr_ready or args.lr_sample or args.sr_sample:
            raise ValueError("--samplesheet already supplies the BAM paths and sample names")
        sheet = args.samplesheet.absolute()
        sibling = sheet.with_name("coverage.csv")
        if not args.coverage_csv and sheet.name == "samplesheet.csv" and sibling.is_file():
            args.coverage_csv = sibling
        sheet_rows = ready_sheet(sheet, depths, args.types, args.seed, args.sex, args.coverage_csv)
    elif args.types or args.coverage_csv:
        raise ValueError("--types and --coverage-csv require --samplesheet")
    elif not depths:
        raise ValueError("Supply --depths for BAM inputs")
    elif args.seed is None:
        args.seed = 37

    for key, technology in TECH.items():
        source = getattr(args, key + "_bam")
        ready = getattr(args, key + "_ready")
        kinds = ("lr", "lrhmw") if key == "lr" else ("sr",)
        rows = [row for row in sheet_rows if row["type"] in kinds]
        if not source and not ready and not rows:
            if any(getattr(args, key + suffix) is not None for suffix in ("_sample", "_callers", "_merge")):
                raise ValueError(f"Supply {technology} BAMs when configuring {technology}")
            continue
        selected = getattr(args, key + "_callers")
        callers = list(SUPPORTED[key]) if selected is None else [c.strip() for c in selected.split(",")]
        if len(set(callers)) != len(callers) or not set(callers) <= set(SUPPORTED[key]):
            raise ValueError(f"Choose distinct --{key}-callers from {','.join(SUPPORTED[key])}")
        merge = getattr(args, key + "_merge") or ("svdb" if len(callers) > 1 else "none")
        if merge != "none" and len(callers) < 2:
            raise ValueError(f"--{key}-merge needs at least two callers")
        if merge == "none" and args.merged_only:
            raise ValueError(f"--merged-only requires a merge for {technology}")
        if not args.samplesheet:
            sample = getattr(args, key + "_sample") or "HG002"
            if source:
                rows = [dict(sample=sample, label=key, bam=source.absolute(), sex=args.sex)]
            else:
                paths = ready_paths(ready, depths)
                rows = [dict(sample=sample, label=key + "_depth-" + d.replace(".", "p"),
                             type=key, bam=paths[d], sex=args.sex, depth_x=d, achieved_depth_x="", seed="")
                        for d in depths]
        for row in rows:
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}", row["sample"]):
                raise ValueError(f"Invalid sample for {row['label']}")
            if row["sex"] not in ("0", "1", "2", "M", "F"):
                raise ValueError(f"Invalid sex for {row['label']}")
            path = row["bam"]
            if path.suffix != ".bam" or (not args.dry_run and not path.is_file()):
                raise ValueError(f"Expected an existing .bam file at {path}")
        yield dict(key=key, technology=technology, depths=depths, callers=callers, merge=merge,
                   source=source, rows=rows)


def write_csv(path, rows, delimiter=","):
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=rows[0], delimiter=delimiter, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    # Preserve timestamps used by the Nextflow cache on a restart.
    if not path.exists() or path.read_text() != buffer.getvalue():
        path.write_text(buffer.getvalue())


def callsets(sheet, expected, metadata, panel):
    # One caller and SVDB-only runs omit the caller column in samplesheet.csv.
    pending = {(label, caller) for label in metadata for caller in expected}
    for row in read_csv(sheet):
        label = row["label"]
        caller = row.get("caller") or expected[0]
        if (label, caller) not in pending or row["sample"] != metadata[label]["sample"] or row.get("settings"):
            raise ValueError(f"Unexpected or duplicate callset in {sheet}")
        pending.remove((label, caller))
        path = sheet.parent / row["vcf"]
        if not path.is_file():
            raise ValueError(f"Missing published VCF {path}")
        sources = ",".join(panel["callers"]) if caller in MERGES else caller
        bam = metadata[label]
        yield dict(sample=row["sample"], label=label, caller=caller, vcf=path,
                   technology=panel["technology"], sources=sources, library=LIBRARIES[bam["type"]],
                   depth_x=bam["depth_x"], achieved_depth_x=bam["achieved_depth_x"], seed=bam["seed"])
    if pending:
        raise ValueError(f"Missing {len(pending)} expected callsets in {sheet}")


def record_tools(args, stage):
    """Keep the resolved per-process image references together, including overrides."""
    info = args.outdir / stage / "pipeline_info"
    trace = max(info.glob("trace-*.tsv"), default=None)
    settings = max(info.glob("run-settings-*.json"), default=None)
    if not trace or not settings:
        print(f"Warning: missing Nextflow trace or settings for {stage}", file=sys.stderr)
        return
    version = json.loads(settings.read_text())["nextflow_version"]
    with trace.open() as stream:
        tasks = csv.DictReader(stream, delimiter="\t")
        if not {"task_id", "process", "container"}.issubset(tasks.fieldnames or []):
            print(f"Warning: incomplete trace fields in {trace}", file=sys.stderr)
            return
        seen = set()
        for task in sorted(tasks, key=lambda row: int(row["task_id"])):
            image = task["process"], task["container"]
            if image not in seen:
                args.tools.append(dict(stage=stage, nextflow=version, process=image[0], container=image[1]))
                seen.add(image)
    if args.tools:
        write_csv(args.outdir / "tools.tsv", args.tools, delimiter="\t")


def nextflow(args, stage, pipeline, sheet, **params):
    launch = args.outdir / "launch" / stage
    completed = launch / "completed"
    # Republishing cached BAMs changes their timestamps and invalidates sv-call.
    if args.resume and completed.exists() and (args.outdir / stage).is_dir():
        print(f"[{stage}] Reusing completed stage", flush=True)
        if not args.dry_run:
            record_tools(args, stage)
        return
    project = args.pipelines_dir / "pipelines" / pipeline
    command = ["nextflow", "run", project, "-profile", args.profile, "-work-dir", args.work_dir / stage]
    extra = {"sv-call": args.call_config, "sv-merge": args.merge_config}.get(pipeline)
    for config in [HERE / "trace.config", *args.config, extra]:
        if config:
            command.extend(["-c", config.absolute()])
    if args.resume and (launch / ".nextflow/history").is_file():
        command.append("-resume")
    if args.fasta and pipeline != "downsample":
        params["fasta"] = args.fasta.absolute()
    for name, value in dict(input=sheet, outdir=args.outdir / stage, **params).items():
        command.extend(["--" + name, value])
    command = list(map(str, command))
    line = shlex.join(command)
    print(f"\n[{stage}] {line}", flush=True)
    if not args.dry_run:
        launch.mkdir(parents=True, exist_ok=True)
        with (args.outdir / "commands.log").open("a") as log:
            print(f"(cd {shlex.quote(str(launch))} && {line})", file=log)
        subprocess.run(command, cwd=launch, check=True)
        record_tools(args, stage)
        completed.touch()


def individual_calls(args, panel, sheet):
    key, callers = panel["key"], panel["callers"]
    options = {}
    if "olwgs" in panel:
        options["sr_platform"] = panel["platform"]
        for name in ("olwgs_ref_csv", "olwgs_dict", "olwgs_image"):
            path = getattr(args, name)
            if path:
                options[name] = path.absolute()
        if not args.dry_run:
            (args.outdir / "olwgs.json").write_text(json.dumps(panel["olwgs"], indent=2) + "\n")
    nextflow(args, key + "/calls", "sv-call", sheet, technology=panel["technology"],
             callers=",".join(callers), merge="false", **options)
    return args.outdir / key / "calls" / ("callsets.csv" if len(callers) > 1 else "samplesheet.csv")


def run_panel(args, panel):
    key, rows, callers = panel["key"], panel["rows"], panel["callers"]
    sheet = args.outdir / (key + ".csv")
    if not args.dry_run:
        columns = ["sample", "label", "bam", "sex"]
        if not panel["source"]:
            columns.append("type")
        write_csv(sheet, [{field: row[field] for field in columns} for row in rows])
    if panel["source"]:
        print(f"[{key}] Downsample {rows[0]['bam']} to {', '.join(panel['depths'])}×")
        nextflow(args, key + "/downsample", "downsample", sheet,
                 depths=",".join(panel["depths"]), seeds=args.seed)
        folder = args.outdir / key / "downsample"
        sheet = folder / "samplesheet.csv"
        if not args.dry_run:
            rows = ready_sheet(sheet, [], key, None, args.sex, folder / "coverage.csv")
            if (sorted(row["depth_x"] for row in rows) != sorted(panel["depths"])
                    or any(row["seed"] != args.seed for row in rows)):
                raise ValueError(f"Unexpected downsampling settings in {folder}")
    else:
        for row in rows:
            print(f"[{row['type']}] {row['label']} at {row['depth_x']}× from {row['bam']}")
    meta = {row["label"]: row for row in rows}

    singles = individual_calls(args, panel, sheet)
    results = []
    if not args.dry_run and not args.merged_only:
        results.extend(callsets(singles, callers, meta, panel))
    method = panel["merge"]
    if method != "none":
        nextflow(args, key + "/merge", "sv-merge", singles, method=method, priority=",".join(callers))
        if not args.dry_run:
            merged = args.outdir / key / "merge" / "samplesheet.csv"
            results.extend(callsets(merged, list(MERGES) if method == "both" else [method], meta, panel))
    return results


def benchmark(args, inputs):
    rows = []
    args.tools = []
    for panel in inputs:
        if args.dry_run:
            methods = panel["merge"]
            include = [] if args.merged_only else list(panel["callers"])
            if methods != "none":
                include.extend(MERGES if methods == "both" else [methods])
            print(f"\n{panel['technology']} benchmark: {', '.join(include)}")
        rows.extend(run_panel(args, panel))
    sheet = args.outdir / "callsets.csv"
    if not args.dry_run:
        write_csv(sheet, sorted(rows, key=lambda x: (x["technology"], Decimal(x["depth_x"]), x["caller"])))
    truth = {}
    if args.truth_vcf:
        truth = dict(truth_vcf=args.truth_vcf.absolute(), truth_bed=args.truth_bed.absolute())
    nextflow(args, "benchmark", "sv-benchmark", sheet, plots="false",
             refine="true" if args.refine else "false", **truth)


def start_run(args, inputs):
    revision = None
    if not args.report_only and shutil.which("git"):
        git = subprocess.run(["git", "-C", args.pipelines_dir, "rev-parse", "HEAD"],
                             capture_output=True, text=True)
        if git.returncode == 0:
            revision = git.stdout.strip()
    fingerprints = {}
    for path in inputs:
        info = path.stat()
        fingerprints[str(path.absolute())] = [info.st_size, info.st_mtime_ns]
    record = dict(arguments=[arg for arg in sys.argv[1:] if arg != "--resume"], cwd=str(Path.cwd()),
                  python=platform.python_version(), pipelines_dir=str(args.pipelines_dir),
                  revision=revision, work_dir=str(args.work_dir), inputs=fingerprints)
    saved = args.outdir / "run.json"
    if args.resume:
        if not saved.is_file() or json.loads(saved.read_text()) != record:
            raise ValueError("--resume needs the original command, input files, environment and pipeline revision")
    else:
        args.outdir.mkdir(parents=True, exist_ok=True)
        if any(args.outdir.iterdir()):
            raise ValueError("Use a fresh --outdir or repeat the original command with --resume")
        with saved.open("x") as stream:
            json.dump(record, stream, indent=2)


def main():
    args = arguments()
    args.outdir = args.outdir.absolute()
    args.pipelines_dir = args.pipelines_dir.resolve()
    args.work_dir = (args.work_dir or args.outdir / "work").absolute()
    bins = SLIDE_BINS if args.by_length else ()
    if args.length_bins is not None:
        bins = tuple(int(v) for v in args.length_bins.split(","))
        if bins[0] != MIN_BP or bins[-1] > MAX_BP or tuple(sorted(set(bins))) != bins:
            raise ValueError("--length-bins needs ascending unique starts from 50 to at most 50000")
    tracks = {}
    files = []
    for spec in args.gene_bed:
        name, sep, path = spec.partition("=")
        if (not sep or not path or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name)
                or name in tracks or name == "ALL"):
            raise ValueError("Use a distinct --gene-bed NAME=PATH for each track. ALL is reserved")
        tracks[name] = None if args.dry_run else read_bed(Path(path))
        files.append(Path(path))
    use_olwgs = any((args.sr_platform, args.olwgs_ref_csv, args.olwgs_dict, args.olwgs_image))
    if args.report_only:
        if (args.samplesheet or args.coverage_csv or args.types or args.depths or args.seed is not None
                or args.lr_bam or args.sr_bam or args.lr_ready or args.sr_ready or args.resume
                or args.truth_vcf or args.truth_bed or args.fasta or args.merged_only or args.config
                or args.call_config or args.merge_config or args.lr_merge or args.sr_merge
                or args.lr_callers or args.sr_callers or args.lr_sample or args.sr_sample or use_olwgs):
            raise ValueError("--report-only uses the saved callsets and depths. Choose a fresh --outdir")
        run = args.report_only.absolute()
        if not args.dry_run and not (run / "callsets.csv").is_file():
            raise ValueError("--report-only needs the original wrapper output containing callsets.csv")
        files.append(run / "callsets.csv")
    else:
        run = args.outdir
        inputs = list(panels(args))
        if not inputs:
            raise ValueError("Supply at least one source or ready BAM for LR or SR")
        if bool(args.truth_vcf) != bool(args.truth_bed):
            raise ValueError("Override --truth-vcf and --truth-bed together")
        sr = next((p for p in inputs if "gatk" in p["callers"]), None)
        if use_olwgs and sr is None:
            raise ValueError("OLWGS options require short reads with the gatk caller")
        if sr and (use_olwgs or any(row.get("platform") for row in sr["rows"])):
            platform, sex = olwgs.selection(sr["rows"], args.sr_platform)
            sr["platform"] = platform
            registry = args.olwgs_ref_csv or olwgs.REGISTRY
            print(f"[sr] OLWGS WGS {platform}/{sex} from {registry}", flush=True)
            sr["olwgs"], assets = olwgs.resolve(registry, args.olwgs_dict or olwgs.DICTIONARY,
                                                args.olwgs_image or olwgs.IMAGE, platform, sex, args.dry_run)
            if sr["olwgs"]:
                print(f"[sr] {len(sr['olwgs']['model_shards'])} model shards from {sr['olwgs']['ref_folders']}")
            files.extend(assets)
        elif sr and not (args.call_config or args.config):
            raise ValueError("For OLWGS set --sr-platform illumina or illuminax or supply the CSV platform "
                             "column. For native gCNV use --call-config. To skip GATK use --sr-callers manta,tiddit")
        if not args.dry_run:
            files.extend([args.truth_vcf, args.truth_bed, args.call_config, args.merge_config, *args.config])
            files.extend([args.samplesheet, args.coverage_csv])
            files.extend(row["bam"] for panel in inputs for row in panel["rows"])
            if args.fasta:
                files.extend([args.fasta, Path(str(args.fasta) + ".fai")])
            for path in files:
                if path and not path.is_file():
                    raise ValueError(f"Missing file {path}")
            if not (args.pipelines_dir / "pipelines/sv-benchmark/main.nf").is_file():
                raise ValueError("Set --pipelines-dir to the util_pipelines checkout")
            if not shutil.which("nextflow"):
                raise ValueError("Nextflow is required. Load the cluster modules or submit via sbatch")
    if not args.dry_run:
        start_run(args, [path for path in files if path])
    if not args.report_only:
        benchmark(args, inputs)
    if args.dry_run:
        print(f"\nReport from {run} to {args.outdir} by depth and ALL/DEL/INS")
        if args.refine:
            print("Include bench and refine stages where available")
        if bins:
            print("Length bin starts (bp):", *bins)
        if tracks:
            print("Inside and outside:", *args.gene_bed)
    else:
        reports(run, args.outdir, bins, tracks, refine=args.refine)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        sys.exit(f"Nextflow failed (exit {exc.returncode}). Check the stage log before using --resume")
    except (OSError, ValueError, KeyError, EOFError, csv.Error) as exc:
        sys.exit(f"sv-benchmark: {exc}")
