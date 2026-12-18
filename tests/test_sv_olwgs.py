"""OLWGS registry and reference conversion checks with tiny synthetic resources."""

import os
from pathlib import Path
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

    def test_round_trip(self):
        # Run the actual helper scripts. Only the GATK executable is replaced.
        original = Path.cwd()
        os.chdir(self.root)
        self.addCleanup(os.chdir, original)
        self.shards.rename("shards.csv")  # The task stages only the model directories.
        self.dictionary.write_text(self.dictionary.read_text().rstrip("\n"))

        def gatk(cmd, check):
            tool = cmd[3]
            if tool == "CollectReadCounts":
                self.assertIn("chrX\t1\t100", Path("counting.interval_list").read_text())
                Path("bam.counts.tsv").write_text(Path("reference.dict").read_text() +
                    "@RG\tID:GATK\tSM:HG002\nCONTIG\tSTART\tEND\tCOUNT\n"
                    "chr1\t1\t100\t10\nchrX\t1\t100\t5\nchrY\t1\t100\t4\n")
            elif tool == "DetermineGermlineContigPloidy":
                counts = Path("counts.tsv").read_text()
                self.assertIn("\nX\t1\t100\t5\n", counts)
                self.assertIn("SN:Y\tLN:500\n@RG\tID:GATK\tSM:HG002\n", counts)
                self.assertNotIn("chrX", counts)
                folder = Path("gcnv_case/ploidy-calls/SAMPLE_0")
                folder.mkdir(parents=True)
                (folder / "contig_ploidy.tsv").write_text("CONTIG\tPLOIDY\n1\t2\nX\t1\nY\t1\n")
            elif tool == "GermlineCNVCaller":
                self.assertIn("CASE", cmd)
            elif tool == "PostprocessGermlineCNVCalls":
                self.assertEqual(cmd.count("--model-shard-path"), 2)
                self.assertEqual([cmd[i+1] for i, v in enumerate(cmd) if v == "--allosomal-contig"], ["X", "Y"])
                Path("gcnv_case/segments.vcf").write_text(
                    "##fileformat=VCFv4.2\n##contig=<ID=X,length=900>\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
                    "X\t1\ta\tN\t<DEL>,<DUP>\t.\tPASS\tEND=100\tGT:CN\t1:0\n")
            else:
                self.fail(tool)
        with patch.object(sys, "path", [str(HELPERS), *sys.path]), patch.object(subprocess, "run", gatk):
            olwgs_case.main("HG002", 0, 25000, 20000)
        vcf = Path("gatk.vcf").read_text()
        self.assertIn("##contig=<ID=chrX,length=900>", vcf)
        self.assertIn("\nchrX\t1\ta\tN\t<DEL>", vcf)
        self.assertIn("END=100", vcf)
        self.assertIn("\nX\t1\t100", Path("model.interval_list").read_text())
