"""OLWGS registry and reference conversion checks with tiny synthetic resources."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "pipelines/sv-benchmark/depth"
HELPERS = ROOT / "modules/local/gatk_gcnv/bin"
with patch.object(sys, "path", [str(ROOT / "bin"), str(HELPERS), *sys.path]):
    import olwgs_gcnv as olwgs
    import olwgs_case


class OlwgsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.registry = self.root / "meta.csv"
        self.registry.write_text(
            "\ufeffplatform,sex,intervals,ploidy_model,ref_folders,pon\n"
            "illumina,M,unused,unused,unused,\n"
            "illuminax,F,unused,unused,unused,\n"
            "IlluminaX,m,model.interval_list,ploidy-model,models/shards.csv,\n")
        self.image = self.root / "gatk.sif"
        self.image.write_text("test")
        self.dictionary = self.root / "model.dict"
        self.dictionary.write_text("@HD\tVN:1.6\n@SQ\tSN:1\tLN:800\n@SQ\tSN:X\tLN:900\n@SQ\tSN:Y\tLN:500\n")
        (self.root / "reference.fa.fai").write_text("chr1\t800\nchrX\t900\nchrY\t500\n")
        (self.root / "model.interval_list").write_text(
            self.dictionary.read_text() + "1\t1\t100\t+\ta\nX\t1\t100\t+\tb\nY\t1\t100\t+\tc\n")
        for folder, contigs in (("ploidy-model", "1XY"), ("models/a", "1"), ("models/b", "XY")):
            path = self.root / folder
            path.mkdir(parents=True)
            (path / "interval_list.tsv").write_text(
                "CONTIG\tSTART\tEND\n" + "".join(f"{c}\t1\t100\n" for c in contigs))
        self.shards = self.root / "models/shards.csv"
        self.shards.write_text("i,refpart\n001,a\n002,b\n")

    def resolve(self):
        return olwgs.resolve(self.registry, self.dictionary, self.image, "illuminax", "M")

    def test_select_and_validate_resources(self):
        options, files = self.resolve()
        self.assertIn(self.shards, files)
        self.assertEqual(options["model_shards"], [str(self.root / "models" / name) for name in "ab"])
        self.assertEqual(options["ploidy_model"], str(self.root / "ploidy-model"))
        with self.assertRaisesRegex(ValueError, "found 0"):
            olwgs.resolve(self.registry, self.dictionary, self.image, "illumina", "F")
        with self.registry.open("a") as stream:
            stream.write("illuminax,M,other,other,other,\n")
        with self.assertRaisesRegex(ValueError, "found 2"):
            self.resolve()

    def test_bad_shards(self):
        self.shards.write_text("i,refpart\n001,a\n002,a\n")
        with self.assertRaisesRegex(ValueError, "unique"):
            self.resolve()
        self.shards.write_text("i,refpart\n001,a\n002,missing\n")
        with self.assertRaisesRegex(ValueError, "interval_list.tsv"):
            self.resolve()

    def test_explicit_panel(self):
        rows = [dict(platform="illumina", sex="2"), dict(platform="ILLUMINA", sex="F")]
        self.assertEqual(olwgs.selection(rows, None), ("illumina", "F"))
        with self.assertRaisesRegex(ValueError, "platform"):
            olwgs.selection(rows, "illuminax")
        rows[1]["platform"] = ""
        with self.assertRaisesRegex(ValueError, "every"):
            olwgs.selection(rows, None)
        self.assertEqual(olwgs.selection(rows, "illumina"), ("illumina", "F"))
        rows[1]["sex"] = "1"
        with self.assertRaisesRegex(ValueError, "sex"):
            olwgs.selection(rows, "illumina")

    def test_csv_cli(self):
        sheet = self.root / "test.csv"
        sheet.write_text("sample,label,bam,type,platform,sex\nHG002,test_20x,reads.bam,sr,IlluminaX,1\n")
        command = [HERE / "run.sh", "--samplesheet", sheet, "--olwgs-ref-csv", self.registry,
                   "--olwgs-dict", self.dictionary, "--olwgs-image", self.image, "--dry-run",
                   "--outdir", self.root / "output"]
        plan = subprocess.run(command, env=dict(os.environ, SV_BENCHMARK_MODULES="0"),
                              capture_output=True, text=True, check=True).stdout
        self.assertIn("illuminax/M", plan)
        self.assertIn("2 model shards", plan)
        self.assertIn("--priority manta,tiddit,gatk", plan)
        self.assertIn("--callers manta,tiddit,gatk --merge false", plan)
        self.assertIn("--sr_platform illuminax", plan)
        self.assertIn(f"--olwgs_ref_csv {self.registry}", plan)
        self.assertEqual(plan.count("[sr/calls]"), 1)
        self.assertNotIn("[sr/gatk]", plan)
        self.assertFalse((self.root / "output").exists())

    def test_platform_required_for_olwgs_only(self):
        command = [HERE / "run.sh", "--sr-ready", "sr.bam", "--depths", "20",
                   "--dry-run", "--outdir", self.root / "output"]
        env = dict(os.environ, SV_BENCHMARK_MODULES="0")
        no_platform = subprocess.run(command, env=env, capture_output=True, text=True)
        self.assertNotEqual(no_platform.returncode, 0)
        self.assertIn("--sr-platform", no_platform.stderr)
        for options in (["--call-config", "native.config"], ["--sr-callers", "manta,tiddit"]):
            plan = subprocess.run([*command, *options], env=env, capture_output=True,
                                  text=True, check=True).stdout
            self.assertNotIn("--sr_platform", plan)
        self.assertFalse((self.root / "output").exists())

    def test_contig_errors(self):
        with self.assertRaisesRegex(ValueError, "length mismatch"):
            olwgs_case.aliases({"1": 100}, {"chr1": 101})
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            olwgs_case.aliases({"1": 100}, {"chr1": 100, "1": 100})
        with self.assertRaisesRegex(ValueError, "No matching"):
            olwgs_case.translated("X", olwgs_case.aliases({"1": 100}, {"chr1": 100}))

    def fake_environment(self):
        gatk = self.root / "gatk"
        shutil.copyfile(ROOT / "tests/fixtures/gcnv/gatk.py", gatk)
        gatk.chmod(0o755)
        (self.root / "activate").write_text('test "$1" = gatk\n')
        (self.root / "python").symlink_to(sys.executable)
        self.dictionary.write_text(self.dictionary.read_text().rstrip("\n"))
        return dict(os.environ, PATH=f"{self.root}:{os.environ['PATH']}")

    def test_round_trip(self):
        # Exercise each helper in a separate directory, with only GATK replaced.
        env = self.fake_environment()

        def stage(name, *args, **inputs):
            task = self.root / name
            task.mkdir()
            for dest, path in inputs.items():
                (task / dest).parent.mkdir(exist_ok=True, parents=True)
                (task / dest).symlink_to(path)
            subprocess.run([sys.executable, "-B", HELPERS / "run_gcnv_case.py", "--java-memory-mb", "100",
                            *args], env=env, cwd=task, check=True)
            return task

        (self.root / "reads.bam").write_text("20")
        counts = stage("counts", "counts", "--olwgs", **{p: self.root / p for p in
            ("reads.bam", "model.dict", "model.interval_list", "reference.fa.fai")})
        models = {"models/1": self.root / "models/b", "models/2": self.root / "models/a"}
        ploidy = stage("ploidy", "ploidy", **models, **{"counts.tsv": counts / "counts.tsv",
                       "ploidy-model": self.root / "ploidy-model"})
        calls = {}
        for dest, model in models.items():
            task = stage(model.name, "shard", model=model, **{"counts.tsv": counts / "counts.tsv",
                         "ploidy-calls": ploidy / "gcnv_case/ploidy-calls"})
            calls[dest.replace("models", "calls")] = task / "gcnv_case/shard-calls"
        post = stage("post", "postprocess", "--sample", "HG002", "--min-quality", "0", **models, **calls,
                     **{"model.dict": self.dictionary, "contigs.json": counts / "contigs.json",
                        "ploidy-calls": ploidy / "gcnv_case/ploidy-calls"})
        vcf = (post / "gatk.vcf").read_text()
        self.assertIn("##contig=<ID=chrX,length=900>", vcf)
        self.assertIn("\nchrX\t1\td20\tN\t<DEL>", vcf)
        self.assertIn("END=100", vcf)
        self.assertIn("\nX\t1\t100", (self.root / "model.interval_list").read_text())

    @unittest.skipUnless(shutil.which("nextflow"), "Needs Nextflow for the parallel workflow test")
    def test_parallel_shards(self):
        env = self.fake_environment()
        env.update(NXF_OFFLINE="true", NXF_DISABLE_CHECK_LATEST="true", SHARD_BARRIER=str(self.root))
        # Two BAMs share the same sample name. The models are in reverse alphabetical order.
        for depth in ("20", "30"):
            (self.root / f"{depth}.bam").write_text(depth)
        (self.root / "reads.bam.bai").touch()
        (self.root / "reference.fa").touch()
        (self.root / "nextflow.config").write_text(
            "executor.cpus = 4\nexecutor.memory = '4 GB'\nprocess.memory = '256 MB'\n"
            "trace.enabled = true\ntrace.fields = 'process,status'\ntrace.file = 'tasks.tsv'\n")
        workflow = ROOT / "subworkflows/local/gatk_gcnv"
        (self.root / "main.nf").write_text(f"""
include {{ GATK_GCNV }} from '{workflow}'
workflow {{
    reads = channel.of('20', '30').map {{ depth ->
        tuple([id: depth, sample: 'HG002'], file(depth + '.bam'), file('reads.bam.bai'))
    }}
    reference = channel.value(tuple(file('reference.fa'), file('reference.fa.fai')))
    models = tuple(file('model.interval_list'), file('model.dict'), file('ploidy-model'),
                   [file('models/b'), file('models/a')])
    GATK_GCNV(reads, reference, models, file('{HELPERS}'), 'chrX,chrY', 0, true, 'test')
    GATK_GCNV.out.vcf.view {{ meta, source, vcf -> meta.id + ' ' + source + ' ' + vcf.text.readLines().last() }}
}}
""")
        run = subprocess.run(["nextflow", "run", "main.nf", "-ansi-log", "false"], cwd=self.root, env=env,
                             capture_output=True, text=True, timeout=90)
        log = run.stdout + run.stderr
        self.assertEqual(run.returncode, 0, log)
        tasks = (self.root / "tasks.tsv").read_text().splitlines()
        for process, count in (("COUNTS", 2), ("PLOIDY", 2), ("SHARD", 4), ("POSTPROCESS", 2)):
            self.assertEqual(tasks.count(f"GATK_GCNV:GATK_GCNV_{process}\tCOMPLETED"), count, tasks)
        for depth in ("20", "30"):
            self.assertIn(f"{depth} gatk chrX\t1\td{depth}\tN\t<DEL>", log)
