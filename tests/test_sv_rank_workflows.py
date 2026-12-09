import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
CLINICAL = ROOT / "examples/sv-clinical-evaluate.slurm.sh"
GIAB = ROOT / "examples/sv-giab-rank.slurm.sh"
COMPARISON_MODELS = ROOT / "pipelines/sv-annotate/assets/rank-models.comparison.json"
HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n##contig=<ID=chr2,length=10000>\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n")
DEL = "chr1\t100\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=160;SVLEN=-60\tGT\t0/1\n"
INS = "chr1\t200\tins\tA\t<INS>\t.\tPASS\tSVTYPE=INS;END=200;SVLEN=2000\tGT\t0/1\n"
BND = "chr1\t500\tbnd\tA\tA]chr2:900]\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
BG = "chr1\t700\tbg\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=780\tGT\t0/1\n"


def tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_decisions(bench):
    bench.mkdir(parents=True)
    (bench / "summary.json").write_text('{"TP-comp":1,"FP":1}')
    for name, row in (("tp-comp", DEL.replace("\t.\tA\t", "\tANN_1\tA\t", 1)), ("fp", INS)):
        with gzip.open(bench / (name + ".vcf.gz"), "wt") as stream:
            stream.write(HEADER + row)


class RankWorkflowTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.env = dict(os.environ, UTIL_PIPELINES_DIR=str(ROOT), SLURM_SUBMIT_DIR=str(self.root))
        (self.root / "query.vcf").write_text(HEADER + DEL + INS + BND + BG)
        (self.root / "calls.csv").write_text(
            "sample,label,vcf,sex,technology,settings\n"
            "SYNTH_ONLY,other,unavailable.vcf,0,hifi,\n"
            "HG002,public30x,query.vcf,1,hifi,baseline\n")
        self.query = self.root / "annot/samples/public30x"
        self.query.mkdir(parents=True)
        subprocess.run([sys.executable, ROOT / "modules/local/query_ids/bin/query_ids.py", self.root / "query.vcf"],
                       cwd=self.query, check=True)
        sha = json.loads((self.query / "query_identity.json").read_text())["sha256"]
        rows = {"lund": ((5, 0), (5, 0), (0, 5)), "stockholm": ((0, 5), (0, 4), (0, 1))}
        index = self.root / "annot/rankings.csv"
        index.write_text("label,model\npublic30x,lund\npublic30x,stockholm\n")
        for model, components in rows.items():
            folder = self.query / "models" / model
            folder.mkdir(parents=True)
            manifest = self.root / "annot/rank_models" / model
            manifest.mkdir(parents=True)
            (manifest / "model.json").write_text(json.dumps({"effective_sha256": model}))
            (folder / "ranking.json").write_text(json.dumps({
                "model": model, "scored_records": 3, "query_sha256": sha, "effective_model_sha256": model}))
            (folder / "rank_coverage.tsv").write_text(
                "category\tstatus\trule\tfield\tnot_reported_score\twith_value\tmissing_value\n"
                "a\tenabled\tlength\tINFO/SVLEN\t0\t1\t2\n")
            with (folder / "ranked.tsv").open("w") as stream:
                print("id\tchrom\tpos\trank_score\trank_components\tcategory:a\tcategory:b", file=stream)
                for allele, pos, (a, b) in zip(("ANN_1", "ins", "bg"), (100, 200, 700), components):
                    print(allele, "chr1", pos, a + b, f"{a}|{b}", a, b, sep="\t", file=stream)

    def launch(self, script, *args, check=True):
        return subprocess.run(["bash", script, *args], cwd=self.root, env=self.env,
                              capture_output=True, text=True, check=check)

    def test_blind_lookup_and_confirmed_split_event(self):
        (self.root / "windows.csv").write_text(
            "callset,event_id,priority,chrom,start,end\n"
            "public30x,split,primary,chr1,120,125\npublic30x,split,primary,chr1,200,200\n"
            "public30x,trans,secondary,chr1,500,500\npublic30x,trans,secondary,chr2,899,900\n"
            "public30x,miss,primary,chr1,420,420\n")
        self.launch(CLINICAL, "candidates", "calls.csv", "windows.csv", "review")
        found = tsv(self.root / "review/candidates.tsv")
        self.assertEqual([(r["event_id"], r["id"]) for r in found], [("split", "ANN_1"), ("split", "ins"), ("trans", "bnd")])
        self.assertEqual(found[-1]["mate_chrom"], "chr2")
        with (self.root / "review/review-template.csv").open() as stream:
            reader = csv.DictReader(stream)
            header = reader.fieldnames
            matched = list(reader)
        self.assertEqual([r["candidate_count"] for r in matched], ["2", "1", "0"])
        pending = self.launch(CLINICAL, "report", "annot", "review/review-template.csv", "out", "2", check=False)
        self.assertNotEqual(pending.returncode, 0)
        self.assertFalse((self.root / "out/k2/clinical_retrieval.tsv").exists())
        matched[0].update(stage="ranked", allele_ids="ANN_1|ins")
        matched[1].update(stage="breakend", allele_ids="bnd")
        matched[2].update(stage="no_raw_call")
        with (self.root / "confirmed.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=header)
            writer.writeheader()
            writer.writerows(matched)
        self.launch(CLINICAL, "report", "annot", "confirmed.csv", "out", "2")
        pair = tsv(self.root / "out/k2/paired_targets.tsv")[0]
        self.assertEqual((pair["lund_first"], pair["lund_last"], pair["lund_status"]), ("2", "3", "tie_crosses_cutoff"))
        self.assertEqual((pair["stockholm_last"], pair["stockholm_status"]), ("2", "definite"))
        totals = {(r["model"], r["drop_category"]): r for r in tsv(self.root / "out/k2/clinical_retrieval.tsv")
                  if r["priority"] == "primary"}
        self.assertEqual((totals["stockholm", ""]["intended"], totals["stockholm", ""]["unranked"]), ("2", "1"))
        self.assertEqual(totals["lund", "b"]["definite"], "1")
        for rule in tsv(self.root / "out/k2/rule_coverage.tsv"):
            self.assertEqual((rule["callsets_with_rule"], rule["with_value"], rule["missing_value"]), ("1", "1", "2"))
        counts = tsv(self.root / "out/k2/paired_retrieval.tsv")
        self.assertTrue(any(r["lund_status"] == "tie_crosses_cutoff" and r["stockholm_status"] == "definite" for r in counts))
        (self.query / "query_identity.json").write_text('{"sha256":"changed"}')
        stale = self.launch(CLINICAL, "report", "annot", "confirmed.csv", "changed", "2", check=False)
        self.assertIn("different frozen query", stale.stderr)

    def test_public_only_handoff_and_reused_decisions(self):
        # A previous run without caller metadata published to samples/ under its settings folder.
        bench = self.root / "old/settings/baseline/samples/public30x/benchmark"
        write_decisions(bench)
        completed = self.launch(GIAB, "calls.csv", "public", "--reuse-annot", "annot", "--reuse-benchmark", "old")
        self.assertIn("Report script SHA-256 ", completed.stdout)
        self.assertIn("Reusing annotation and ranking from", completed.stdout)
        self.assertIn("Reusing GIAB benchmark results from", completed.stdout)
        self.assertIn("Writing category effects for the top 100 review slots.", completed.stdout)
        self.assertIn(f"Completed. Report files are in {self.root / 'public/report'}", completed.stdout)
        self.assertIn("Selected 1 public HG002 callset(s) with 2 callset/model pairs.", completed.stderr)
        self.assertIn("Wrote 3 GIAB rank tables", completed.stderr)
        with (self.root / "public/queries.csv").open() as stream:
            qs = list(csv.DictReader(stream))
        self.assertEqual([(r["sample"], r["sex"], r["vcf"]) for r in qs],
                         [("HG002", "1", str(self.root / "query.vcf"))])
        self.assertEqual(len(tsv(self.root / "public/report/giab_rank_alleles.tsv")), 8)
        self.assertTrue((self.root / "public/report/k50/giab_category_effects.tsv").is_file())
        (self.root / "query.vcf").write_text(HEADER.replace("HG002", "SYNTH_ONLY") + DEL)
        invalid = self.launch(GIAB, "calls.csv", "invalid", "--reuse-annot", "annot", "--reuse-benchmark", "old", check=False)
        self.assertIn("does not match the single HG002 sample", invalid.stderr)
        self.assertEqual(invalid.returncode, 2)
        self.assertIn("Failed during HG002 input preparation (exit 2).", invalid.stderr)
        self.assertFalse((self.root / "invalid/queries.csv").exists())

    def test_missing_host_python_uses_cached_image_for_all_helpers(self):
        bench = self.root / "bench/settings/baseline/callsets/merged/public30x/benchmark"
        write_decisions(bench)
        commands = self.root / "commands"
        commands.mkdir()
        (commands / "python3").write_text("#!/bin/sh\nexit 127\n")
        (commands / "singularity").write_text(
            f"#!{sys.executable}\n"
            "import os, sys\n"
            "from pathlib import Path\n"
            "args = sys.argv[2:]\n"
            "assert sys.argv[1] == 'exec'\n"
            "while args[0] == '--bind': args = args[2:]\n"
            "assert args[1] == 'python'\n"
            "with (Path.cwd() / 'images').open('a') as log: print(args[0], file=log)\n"
            "os.execv(sys.executable, [sys.executable, *args[2:]])\n"
        )
        for path in commands.iterdir():
            path.chmod(0o755)
        self.env["PATH"] = str(commands) + os.pathsep + self.env["PATH"]
        self.env.pop("UTIL_PIPELINES_PYTHON", None)
        self.env["NXF_SINGULARITY_CACHEDIR"] = str(self.root)
        image = self.root / "quay.io-biocontainers-pysam-0.24.1--py312hf5ad864_0.img"
        image.touch()
        self.launch(GIAB, "calls.csv", "public", "--reuse-annot", "annot", "--reuse-benchmark", "bench")
        self.assertEqual((self.root / "images").read_text().splitlines(), [str(image)] * 5)
        self.assertTrue((self.root / "public/report/k100/giab_category_effects.tsv").is_file())

    def test_fresh_stages_get_the_same_public_query_and_independent_resume_directories(self):
        write_decisions(self.root / "bench/settings/baseline/callsets/merged/public30x/benchmark")
        commands = self.root / "commands"
        commands.mkdir()
        (commands / "module").write_text("#!/bin/sh\nexit 0\n")
        (commands / "nextflow").write_text(
            "#!/usr/bin/env python3\nimport json, os, shutil, sys\nfrom pathlib import Path\n"
            "root = Path(os.environ['SLURM_SUBMIT_DIR'])\nargs = sys.argv[1:]\n"
            "stage = Path(args[1]).name\n"
            "with (root/'invocations').open('a') as f: print(json.dumps([str(Path.cwd()), args]), file=f)\n"
            "src = root / {'sv-annotate':'annot','sv-benchmark':'bench'}[stage]\n"
            "shutil.copytree(src, args[args.index('--outdir')+1])\n")
        for path in commands.iterdir():
            path.chmod(0o755)
        self.env["PATH"] = str(commands) + os.pathsep + self.env["PATH"]
        (self.root / "ref.fa").touch()
        (self.root / "resources.json").touch()
        self.launch(GIAB, "calls.csv", "fresh", "--label", "public30x", "--fasta", "ref.fa",
                    "--resources", "resources.json")
        stages = [json.loads(r) for r in (self.root / "invocations").read_text().splitlines()]
        self.assertEqual([Path(args[1]).name for _, args in stages], ["sv-annotate", "sv-benchmark"])
        self.assertNotEqual(stages[0][0], stages[1][0])
        self.assertNotEqual(*(args[args.index("-work-dir") + 1] for _, args in stages))
        for _, args in stages:
            self.assertEqual(args[args.index("--input")+1], str(self.root / "fresh/queries.csv"))
            self.assertEqual(args[args.index("--fasta")+1], str(self.root / "ref.fa"))
        self.assertIn("lund,stockholm", stages[0][1])
        self.assertNotIn("--resources", stages[1][1])
        self.assertTrue((self.root / "fresh/report/k100/giab_category_effects.tsv").is_file())

    def test_comparison_manifest_with_two_public_technology_rows(self):
        sheet = self.root / "calls.csv"
        with sheet.open("a") as stream:
            stream.write("GIAB-NA24385-251219,public-sr,sr.vcf,1,shortread,\n")
        (self.root / "sr.vcf").write_text(HEADER.replace("HG002", "GIAB-NA24385-251219") + DEL)
        out = self.root / "comparison"
        subprocess.run(
            [sys.executable, ROOT / "bin/sv-giab-rank-inputs.py", "--input", sheet, "--outdir", out,
             "--annot", self.root / "annot", "--benchmark", self.root / "bench",
             "--rank-models", COMPARISON_MODELS], check=True,
        )
        with (out / "ranks.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        labels = {row["label"] for row in json.loads(COMPARISON_MODELS.read_text())}
        self.assertEqual({(row["technology"], row["model"]) for row in rows},
                         {(tech, model) for tech in ("hifi", "shortread") for model in labels})


@unittest.skipUnless(importlib.util.find_spec("genmod"), "model preparation requires GENMOD")
class EffectiveRankModelTest(unittest.TestCase):
    def test_inheritance_model_socket_stays_in_configured_scratch(self):
        script = ROOT / "modules/local/genmod_models/bin/model_evidence.py"
        with tempfile.TemporaryDirectory() as temporary:
            work = Path(temporary) / ("long-work-directory-" * 6)
            work.mkdir()
            scratch = Path(temporary) / ("long-configured-scratch-" * 6)
            scratch.mkdir()
            (work / "annotations.vcf").write_text(HEADER + INS)
            genmod = work / "genmod"
            genmod.write_text(
                f"#!{sys.executable}\n"
                "from multiprocessing.connection import arbitrary_address\n"
                "import os, sys\n"
                "from pathlib import Path\n"
                "source = Path(sys.argv[-1]).read_text()\n"
                "if sys.argv[1] == 'models':\n"
                "    address = Path(arbitrary_address('AF_UNIX'))\n"
                "    assert len(os.fsencode(address)) < 108\n"
                "    assert address.parent.resolve().parent.samefile(os.environ['EXPECTED_TMPDIR'])\n"
                "    assert sys.argv[sys.argv.index('--temp_dir') + 1] == '.'\n"
                "    for tag in ('GeneticModels', 'ModelScore'):\n"
                "        source = source.replace('#CHROM', f'##INFO=<ID={tag},Number=.,Type=String,"
                "Description=\"Fixture\">\\n#CHROM')\n"
                "    source = source.replace('\\tGT\\t', ';GeneticModels=AD;ModelScore=3\\tGT\\t')\n"
                "Path(sys.argv[sys.argv.index('--outfile') + 1]).write_text(source)\n"
            )
            genmod.chmod(0o755)
            for directory in (scratch, None):
                with self.subTest(tmpdir=directory):
                    env = dict(os.environ, PATH=str(work) + os.pathsep + os.environ["PATH"],
                               EXPECTED_TMPDIR=str(directory or work))
                    if directory is not None:
                        env["TMPDIR"] = str(directory)
                    else:
                        env.pop("TMPDIR", None)
                    subprocess.run([sys.executable, script, "--sample", "HG002", "--sex", "1",
                                    "--processes", "4"], cwd=work, env=env, check=True)
                    self.assertIn("GeneticModels=AD;ModelScore=3\tGT\t0/1", (work / "modeled.vcf").read_text())

    def test_frequency_swap_and_shared_frequency_rules(self):
        assets = ROOT / "pipelines/sv-annotate/assets"
        script = ROOT / "modules/local/rank_model/bin/prepare_model.py"
        fields = ["POP_GNOMAD_LR_AOU_FREQ", "POP_GNOMAD_LR_HPRC_HGSVC_FREQ", "clinical_genomics_loqusFrq"]
        with tempfile.TemporaryDirectory() as temporary:
            work = Path(temporary)
            manifests = {}
            for label, model, disabled in (
                ("lund-hifi", "sv_rank_model_v5.3.ini", ["variant_type"]),
                ("stockholm-hifi", "grch38_rank_model_svs_-v1.1-.ini", []),
            ):
                (work / "source.ini").write_bytes((assets / model).read_bytes())
                settings = {
                    "model": {"label": label, "source": model, "disable_categories": disabled,
                              "frequency_panel": "hifi"},
                    "resources": {"population_frequency_info": fields, "vep_pli": True,
                                  "genmod_reduced_penetrance": True},
                }
                (work / "settings.json").write_text(json.dumps(settings))
                subprocess.run([sys.executable, script], cwd=work, check=True)
                manifests[label] = json.loads((work / "model.json").read_text())
            lund, stockholm = manifests.values()
            self.assertEqual(lund["disabled_categories"], ["variant_type"])
            self.assertFalse(any(rule["category"] == "variant_type" for rule in lund["rules"]))
            for manifest in (lund, stockholm):
                frequency = [rule["info_key"] for rule in manifest["rules"]
                             if rule["category"] == "allele_frequency"]
                self.assertEqual(frequency, fields)
            self.assertTrue(stockholm["needs_inheritance"])
            self.assertFalse(lund["needs_inheritance"])


if __name__ == "__main__":
    unittest.main()
