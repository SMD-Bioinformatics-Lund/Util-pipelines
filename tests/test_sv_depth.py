"""Small local tests. No cluster, containers or real BAMs required."""

import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
DEPTH = ROOT / "pipelines/sv-benchmark/depth"
ENTRY = ROOT / "examples/sv-depth.slurm.sh"
ARCHIVE = ROOT / "local_notes/2-sv-merge-benchmark-stratified"
EXPECTED = Path(os.environ.get("SV_DEPTH_EXPECTED", ROOT / "results/hg002-truvari"))
with patch.object(sys, "path", [str(DEPTH), *sys.path]):
    import run
    import metrics


def tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class BenchmarkTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.output = self.root / "output"

    def cli(self, *args, success=True):
        result = subprocess.run([ENTRY, "--outdir", self.output, *args], cwd=self.root,
                                env=dict(os.environ, SV_BENCHMARK_MODULES="0"), text=True, capture_output=True)
        self.assertEqual(result.returncode == 0, success, result.stdout + result.stderr)
        return result.stdout if success else result.stderr

    def test_mix_ready_and_source(self):
        plan = self.cli("--lr-ready", "reads/{depth}.bam", "--sr-bam", "source.bam",
                        "--depths", "20,25", "--lr-callers", "sniffles2,sawfish",
                        "--lr-merge", "both", "--sr-callers", "tiddit", "--dry-run")
        self.assertNotIn("[lr/downsample]", plan)
        self.assertNotIn("[sr/merge]", plan)
        self.assertIn("reads/25.bam", plan)
        self.assertIn("--method both --priority sniffles2,sawfish", plan)
        self.assertIn("--depths 20,25 --seeds 37", plan)
        self.assertEqual(plan.count("[benchmark]"), 1)
        self.assertIn("--plots false --refine false", plan)
        self.assertFalse(self.output.exists())

    def test_refine_only_applies_to_benchmark(self):
        sheet = self.root / "bams.csv"
        run.write_csv(sheet, [dict(sample="HG002", label=f"{kind}_{depth}x", type=kind,
                                   bam=f"{kind}_{depth}.bam", sex="M")
                              for kind in ("lr", "sr", "lrhmw") for depth in (20, 25, 30)])
        plan = self.cli("--samplesheet", sheet, "--types", "lr,sr,lrhmw", "--depths", "20,25,30",
                        "--sr-platform", "illuminax", "--lr-callers", "sawfish,sniffles2",
                        "--sr-callers", "manta,tiddit,gatk", "--lr-merge", "svdb",
                        "--sr-merge", "svdb", "--refine", "--dry-run")
        commands = [line for line in plan.splitlines() if "nextflow run" in line]
        self.assertEqual([cmd.split()[0] for cmd in commands],
                         ["[lr/calls]", "[lr/merge]", "[sr/calls]", "[sr/merge]", "[benchmark]"])
        self.assertIn("--plots false --refine true", commands[-1])
        self.assertEqual(plan.count("--refine"), 1)
        self.assertNotIn("-resume", plan)
        self.assertFalse(self.output.exists())

    @unittest.skipUnless(shutil.which("nextflow"), "Needs Nextflow to resolve the shared reference config")
    def test_slurm_builds_tiddit_index_by_default(self):
        project = ROOT / "pipelines/sv-call"
        result = subprocess.run(
            ["nextflow", "-C", project / "nextflow.config", "config", project, "-profile", "slurm,singularity", "-flat"],
            cwd=self.root, env=dict(os.environ, NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true"),
            capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("params.tiddit_assembly = true", result.stdout.splitlines())
        self.assertIn("params.tiddit_bwa_index_dir = null", result.stdout.splitlines())

    def test_slurm_spool(self):
        spool = self.root / "slurm_script"
        shutil.copy(ENTRY, spool)
        project = self.root / "project"
        project.mkdir()
        (project / "util_pipelines").symlink_to(ROOT, target_is_directory=True)
        for submit, checkout in ((project, ""), (ROOT, ""), (self.root, str(ROOT))):
            env = dict(os.environ, SLURM_JOB_ID="42", SLURM_SUBMIT_DIR=str(submit),
                       SV_BENCHMARK_MODULES="0", UTIL_PIPELINES_DIR=checkout)
            plan = subprocess.run([spool, "--lr-ready", "reads.bam", "--depths", "20",
                                   "--outdir", self.output, "--dry-run"], cwd=self.root, env=env,
                                  text=True, capture_output=True, check=True).stdout
            self.assertIn(str(ROOT / "pipelines/sv-call"), plan)
            self.assertIn(str(submit / "reads.bam"), plan)
        self.assertFalse(self.output.exists())

    def test_slurm_without_python(self):
        spool = self.root / "slurm_script"
        shutil.copy(ENTRY, spool)
        self.assertIn("#SBATCH --output=slurm_logs/%x-%j.log", spool.read_text())
        # A minimal batch PATH with no Python until the module adds it.
        commands = self.root / "commands"
        commands.mkdir()
        for name in ("dirname", "readlink"):
            (commands / name).symlink_to(shutil.which(name))
        (self.root / "python3").symlink_to(sys.executable)
        startup = self.root / "modules.sh"
        startup.write_text("""
module() {
    echo "$2" >> "$PWD/loaded"
    case "$2" in
        GCCcore/12.3.0) gcc_loaded=1 ;;
        Python/3.11.3) [[ "$gcc_loaded" == 1 ]] && export PATH="$PWD:$PATH" ;;
    esac
}
""")
        env = dict(os.environ, PATH=str(commands), BASH_ENV=str(startup), SLURM_JOB_ID="42",
                   SLURM_SUBMIT_DIR=str(self.root), UTIL_PIPELINES_DIR=str(ROOT),
                   SV_BENCHMARK_MODULES="1", UTIL_PIPELINES_PYTHON="")
        cmd = [spool, "--lr-ready", "reads.bam", "--depths", "20", "--outdir", self.output, "--dry-run"]
        result = subprocess.run(cmd, env=env, cwd=self.root, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("[benchmark]", result.stdout)
        self.assertEqual((self.root / "loaded").read_text().splitlines()[-2:],
                         ["GCCcore/12.3.0", "Python/3.11.3"])
        env.update(SV_BENCHMARK_MODULES="0", UTIL_PIPELINES_PYTHON=sys.executable)
        subprocess.run(cmd, env=env, cwd=self.root, text=True, capture_output=True, check=True)
        env["UTIL_PIPELINES_PYTHON"] = "missing-python"
        missing = subprocess.run(cmd, env=env, cwd=self.root, text=True, capture_output=True)
        self.assertNotEqual(missing.returncode, 0)
        self.assertIn("UTIL_PIPELINES_PYTHON", missing.stderr)
        self.assertFalse(self.output.exists())

    def test_bad_settings_fail_before_running(self):
        for options in (["--lr-ready", "one.bam"], ["--lr-bam", "x.bam", "--lr-callers", "manta"],
                        ["--lr-bam", "x.bam", "--truth-vcf", "truth.vcf.gz"],
                        ["--sr-ready", "20=a.bam", "--sr-ready", "25=b.bam", "--length-bins", "50,300,100"],
                        ["--sr-bam", "x.bam", "--sr-merge", "none", "--merged-only"]):
            with self.subTest(options=options):
                self.cli("--depths", "20,25", "--dry-run", *options, success=False)
        self.assertFalse(self.output.exists())

    def test_csv_handoffs(self):
        # Join on the label, even if Nextflow publishes in a different order.
        bams = self.root / "samplesheet.csv"
        run.write_csv(bams, [dict(label=label, sample="HG002", bam=f"{label}/reads.bam", sex=1)
                             for label in "ab"])
        run.write_csv(self.root / "coverage.csv", [
            dict(label="b", requested="25", mode="depth", seed=37, achieved_depth="25.1"),
            dict(label="a", requested="20", mode="depth", seed=37, achieved_depth="19.9")])
        plan = self.cli("--input", bams, "--types", "lr", "--dry-run")
        self.assertIn("[lr] a at 20×", plan)
        self.assertIn("[lr] b at 25×", plan)
        self.assertNotIn("[lr/downsample]", plan)
        ready = run.ready_sheet(bams, ["20", "25"], "lr", 37, "M", self.root / "coverage.csv")
        meta = {r["label"]: r for r in ready}
        panel = dict(technology="hifi", callers=["sawfish", "sniffles2"])
        sheet = self.root / "merged.csv"
        rows = [dict(sample="HG002", label=label, vcf=f"{label}/merged.vcf.gz") for label in "ab"]
        for row in rows:
            path = self.root / row["vcf"]
            path.parent.mkdir()
            path.touch()
        run.write_csv(sheet, rows)
        calls = list(run.callsets(sheet, ["svdb"], meta, panel))
        self.assertEqual(calls[0]["achieved_depth_x"], "19.9")
        self.assertEqual(calls[0]["caller"], "svdb")
        self.assertEqual(calls[0]["sources"], "sawfish,sniffles2")
        run.write_csv(sheet, rows[:1])
        with self.assertRaisesRegex(ValueError, "Missing"):
            list(run.callsets(sheet, ["svdb"], meta, panel))

    def test_existing_sv_call_example(self):
        sheet = ROOT / "pipelines/sv-call/assets/samplesheet.csv"
        plan = self.cli("--samplesheet", sheet, "--sr-platform", "illumina", "--dry-run")
        self.assertIn("--callers sawfish,sniffles2", plan)
        self.assertIn("--sr_platform illumina", plan)
        self.assertIn("--callers manta,tiddit,gatk", plan)
        self.assertIn("--priority manta,tiddit,gatk", plan)
        self.assertNotIn("/downsample", plan)
        self.assertFalse(self.output.exists())

    def test_historical_csv_filters_and_labels(self):
        folder = self.root / "input"
        folder.mkdir()
        sheet = folder / "panel.csv"
        sheet.write_text("\ufeffsample,label,type,bam,sex\n"
                         'HG002,HG002_20x_seed37_lr,lr,"reads/lr,20.bam",1\n'
                         "HG002,HG002_25x_seed37_lr,lr,reads/lr25.bam,1\n"
                         "HG002,HG002_20x_seed38_lr,lr,reads/other.bam,1\n"
                         "HG002-HMW,HG002_20x_seed37_lrhmw,lrhmw,reads/hmw.bam,1\n"
                         "HG002,HG002_20x_seed37_sr,sr,reads/sr.bam,\n")
        plan = self.cli("--samplesheet", sheet, "--types", "lr", "--seed", "37",
                        "--depths", "20", "--merged-only", "--dry-run")
        self.assertIn(str(folder / "reads/lr,20.bam"), plan)
        self.assertNotIn("25x_seed", plan)
        self.assertNotIn("seed38", plan)
        self.assertNotIn("lrhmw", plan)
        self.assertNotIn("[sr/calls]", plan)
        self.assertFalse(self.output.exists())
        ready = run.ready_sheet(sheet, ["20"], "lr,lrhmw", 37, "M", None)
        self.assertEqual([(r["sample"], r["type"], r["sex"], r["seed"]) for r in ready],
                         [("HG002", "lr", "1", 37), ("HG002-HMW", "lrhmw", "1", 37)])

    def test_legacy_and_native_labels_without_type(self):
        sheet = self.root / "panel.csv"
        sheet.write_text("sample,label,bam,sex\n"
                         "HG002,HG002_25x_seed37_lr,lr.bam,1\n"
                         "HG002,sr_depth-20p5_seed-40,sr.bam,\n")
        plan = self.cli("--samplesheet", sheet, "--sr-callers", "manta,tiddit", "--dry-run")
        self.assertIn("[lr] HG002_25x_seed37_lr at 25×", plan)
        self.assertIn("[sr] sr_depth-20p5_seed-40 at 20.5×", plan)
        self.assertNotIn("gatk", plan)

    def test_invalid_sheets_and_conflicts(self):
        sheet = self.root / "panel.csv"
        for content in ("sample,label,vcf\nHG002,lr,only.vcf\n",
                        "sample,label,bam\nHG002,untyped_20x,a.bam\n",
                        "sample,label,bam\nHG002,lr,a.bam\n",
                        "sample,label,bam\nHG002,lr_20x,a.bam\nHG002,lr_20x,b.bam\n",
                        "sample,label,bam,depth_x\nHG002,lr_20x,a.bam,25\n"):
            sheet.write_text(content)
            self.cli("--samplesheet", sheet, "--dry-run", success=False)
        sheet.write_text("sample,label,bam\nHG002,lr_20x,a.bam\n")
        for options in (["--lr-bam", "source.bam"], ["--depths", "20,30"], ["--types", "sr"]):
            self.cli("--samplesheet", sheet, "--dry-run", *options, success=False)
        self.assertFalse(self.output.exists())

    def test_bed_length_and_empty_groups(self):
        folder = self.root / "benchmark/callsets/sawfish/lr/benchmark"
        folder.mkdir(parents=True)
        run.write_csv(self.root / "callsets.csv", [dict(label="lr", technology="hifi", caller="sawfish",
                      sources="sawfish", depth_x=20, achieved_depth_x="", seed="")])
        # Different anchors and lengths on the two sides of the match.
        records = {"TP-base": (101, 299), "TP-comp": (102, 300), "FP": (50, -51), "FN": (200, 50000)}
        for outcome, (pos, size) in records.items():
            ref, alt = "A" * (1 + max(-size, 0)), "A" * (1 + max(size, 0))
            with gzip.open(folder / (outcome.lower() + ".vcf.gz"), "wt") as stream:
                stream.write("##contig=<ID=chr1,length=100000>\n")
                stream.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\n")
        summary = folder / "summary.json"
        summary.write_text(json.dumps(dict.fromkeys(records, 1)))
        bed = self.root / "exons.bed.gz"
        with gzip.open(bed, "wt") as stream:
            stream.write("chr1\t100\t101\nchr1\t100\t101\n")
        self.cli("--report-only", self.root, "--gene-bed", f"exons={bed}", "--length-bins", "50,300")
        total, deletion, insertion = tsv(self.output / "metrics.tsv")
        self.assertNotIn("stage", total)
        self.assertEqual(total["f1"], "0.5")
        self.assertEqual((deletion["precision"], deletion["recall"], deletion["f1"]), ("0.0", "", ""))
        self.assertEqual(insertion["recall"], "0.5")
        sizes = tsv(self.output / "length_groups.tsv")
        self.assertEqual((sizes[0]["TP-base"], sizes[0]["TP-comp"]), ("1", "0"))
        self.assertEqual((sizes[3]["TP-comp"], sizes[3]["FN"]), ("1", "1"))
        regions = tsv(self.output / "regions.tsv")
        self.assertEqual(len(regions), 18)
        self.assertEqual([regions[0][key] for key in metrics.OUTCOMES], ["1", "0", "1", "0"])
        summary.write_text(json.dumps(dict.fromkeys(records, 0)))
        with self.assertRaisesRegex(ValueError, "disagree"):
            metrics.decisions(folder, (), {})

    def test_refined_depth_reports(self):
        folder = self.root / "benchmark/callsets/sawfish/lr/benchmark"
        folder.mkdir(parents=True)
        run.write_csv(self.root / "callsets.csv", [dict(label="lr", technology="hifi", caller="sawfish",
                      sources="sawfish", depth_x=20, achieved_depth_x="", seed="")])
        header = "##contig=<ID=chr1,length=10000>\n"
        deletion = f"chr1\t101\t.\t{'A' * 51}\tA\t.\tPASS\t."
        insertion = f"chr1\t701\t.\tA\t{'A' * 301}\t.\tPASS\t."
        # Refinement rescues the deletion. The other FP and FN stay unmatched.
        for outcome in metrics.OUTCOMES:
            with gzip.open(folder / f"{outcome.lower()}.vcf.gz", "wt") as vcf:
                vcf.write(header)
                if outcome in ("FP", "FN"):
                    vcf.write(f"{deletion}\n{insertion}\n")
        (folder / "summary.json").write_text(json.dumps({"TP-base": 0, "TP-comp": 0, "FP": 2, "FN": 2}))
        for side, unmatched in (("base", "FN"), ("comp", "FP")):
            with gzip.open(folder / f"refine.{side}.vcf.gz", "wt") as vcf:
                vcf.write(header)
                vcf.write(f"{deletion}\tGT:BD:BK\t0/1:TP:gm\n")
                vcf.write(f"{insertion}\tGT:BK:BD\t0/1:.:{unmatched}\n")
        summary = folder / "refine.variant_summary.json"
        summary.write_text(json.dumps(dict.fromkeys(metrics.OUTCOMES, 1)))
        bed = self.root / "genes.bed"
        bed.write_text("chr1\t100\t151\n")
        self.cli("--report-only", self.root, "--refine", "--length-bins", "50,300", "--gene-bed", f"genes={bed}")
        for table in ("metrics", "length_groups", "regions"):
            rows = tsv(self.output / f"{table}.tsv")
            deletions = {r["stage"]: r["f1"] for r in rows if r["svtype"] == "DEL"
                         and r["min_bp"] == "50" and r.get("overlap", "inside") == "inside"}
            self.assertEqual(deletions, {"bench": "0", "refine": "1.0"})
        totals = [r for r in tsv(self.output / "metrics.tsv") if r["svtype"] == "ALL"]
        self.assertEqual([(r["stage"], r["f1"]) for r in totals], [("bench", "0"), ("refine", "0.5")])
        summary.write_text(json.dumps(dict.fromkeys(metrics.OUTCOMES, 0)))
        with self.assertRaisesRegex(ValueError, "disagree.*refine.variant_summary"):
            metrics.decisions(folder, (), {}, refined=True)

    def test_no_refinable_regions(self):
        folder = self.root / "benchmark/callsets/sawfish/lr/benchmark"
        folder.mkdir(parents=True)
        run.write_csv(self.root / "callsets.csv", [dict(label="lr", technology="hifi", caller="sawfish",
                      sources="sawfish", depth_x=20, achieved_depth_x="", seed="")])
        for outcome in metrics.OUTCOMES:
            with gzip.open(folder / f"{outcome.lower()}.vcf.gz", "wt") as vcf:
                vcf.write("##contig=<ID=chr1,length=10000>\n")
        (folder / "summary.json").write_text(json.dumps(dict.fromkeys(metrics.OUTCOMES, 0)))
        assessment = folder.parent / "assessment.json"
        assessment.write_text('{"refinement":"no_candidate_regions"}')
        self.cli("--report-only", self.root, "--refine")
        self.assertEqual([r["stage"] for r in tsv(self.output / "metrics.tsv")], ["bench"] * 3)
        assessment.write_text('{"refinement":"not_requested"}')
        with self.assertRaisesRegex(ValueError, "Missing refined results"):
            metrics.reports(self.root, self.output, (), {}, refine=True)

    @unittest.skipUnless((ARCHIVE / "callsets/svdb/HG002_20x_seed37_lr/benchmark/summary.json").is_file()
                         and (EXPECTED / "length_groups.tsv").is_file(),
                         "Local public HG002 archive unavailable")
    def test_archived_hifi_svdb(self):
        (self.root / "benchmark").symlink_to(ARCHIVE, target_is_directory=True)
        run.write_csv(self.root / "callsets.csv", [
            dict(label=f"HG002_{d}x_seed37_lr", technology="hifi", caller="svdb",
                 sources="sawfish,sniffles2", depth_x=d, achieved_depth_x="", seed=37)
            for d in (20, 25, 30)])
        self.cli("--report-only", self.root, "--by-length")
        for name in ("metrics.tsv", "length_groups.tsv"):
            def key(row):
                return tuple(row[k] for k in ("depth_x", "svtype", "min_bp", "max_bp"))
            expected = {key(r): r for r in tsv(EXPECTED / name)
                        if r["library"] == "HiFi" and r["method"] == "SVDB"
                        and r["depth_x"] in ("20", "25", "30")}
            actual = {key(r): r for r in tsv(self.output / name)}
            self.assertEqual(actual.keys(), expected.keys())
            for k, row in actual.items():
                for field in (*metrics.OUTCOMES, "query", "truth", "precision", "recall", "f1"):
                    self.assertAlmostEqual(float(row[field]), float(expected[k][field]), places=12)


if __name__ == "__main__":
    unittest.main()
