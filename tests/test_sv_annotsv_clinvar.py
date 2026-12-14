import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from urllib.parse import unquote

try:
    import pysam
except ImportError:
    pysam = None


ROOT = Path(__file__).resolve().parents[1]
MODULES = ROOT / "modules/local"
FILTER = MODULES / "annotsv/bin/exclude_clinvar.py"
ENRICH = MODULES / "lund_enrich/bin/enrich.py"
MODEL = MODULES / "rank_model/bin/prepare_model.py"


class AnnotSVComparisonTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.work = Path(temporary.name)

    def invoke(self, script, *args, check=True):
        return subprocess.run([sys.executable, "-B", script, *args], cwd=self.work,
                              text=True, capture_output=True, check=check)

    def database(self):
        root = self.work / "annotations/Annotations_Human"
        pathogenic = root / "FtIncludedInSV/PathogenicSV/GRCh38"
        benign = root / "SVincludedInFt/BenignSV/GRCh38"
        small = root / "FtIncludedInSV/PathogenicSNVindel/GRCh38"
        for folder in (pathogenic, benign, small):
            folder.mkdir(parents=True)
            (folder / "clinvar.vcf.gz").touch()
        for kind in ("Loss", "Gain"):
            (pathogenic / f"pathogenic_{kind}_SV_GRCh38.sorted.bed").touch()
            (benign / f"benign_{kind}_SV_GRCh38.sorted.bed").touch()
        loss = pathogenic / "pathogenic_Loss_SV_GRCh38.sorted.bed"
        loss.write_text("1\t10\t90\ttrait\t\tCLN:11\t1:10-90\n"
                        "1\t10\t90\ttrait\t\tHI3:GENE\t1:10-90\n")
        (benign / "benign_Gain_SV_GRCh38.sorted.bed").write_text(
            "1\t10\t90\tCLN:12\t1:10-90\tCLN\n1\t10\t90\tTS40:GENE\t1:10-90\tTS\n")
        (small / "pathogenic_SNVindel_GRCh38.sorted.bed").write_text("1\t10\t11\ttrait\t\tCLN:13\t1:10-11\n")
        return loss

    def test_filter_keeps_independent_sources_and_empty_tracks(self):
        loss = self.database()
        self.invoke(FILTER)
        filtered = self.work / "filtered"
        self.assertIn("CLN:11", loss.read_text())
        self.assertFalse(list(filtered.rglob("clinvar*.vcf.gz")))
        beds = {path.name: path.read_text() for path in filtered.rglob("*.bed")}
        self.assertEqual(beds["pathogenic_Loss_SV_GRCh38.sorted.bed"], "1\t10\t90\ttrait\t\tHI3:GENE\t1:10-90\n")
        self.assertEqual(beds["benign_Gain_SV_GRCh38.sorted.bed"], "1\t10\t90\tTS40:GENE\t1:10-90\tTS\n")
        self.assertEqual(beds["pathogenic_SNVindel_GRCh38.sorted.bed"], "")
        counts = json.loads((self.work / "annotsv.no_clinvar.json").read_text())
        self.assertEqual(sum(row["removed"] for row in counts.values()), 3)

    def test_ambiguous_source_fails(self):
        loss = self.database()
        loss.write_text("1\t10\t90\ttrait\t\tCLN:11;HI3:GENE\t1:10-90\n")
        result = self.invoke(FILTER, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Ambiguous ClinVar source", result.stderr)

    @unittest.skipIf(pysam is None, "VCF round trip requires pysam")
    def test_empty_callset_keeps_paired_headers(self):
        header = ("##fileformat=VCFv4.2\n##contig=<ID=1,length=5000>\n"
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH\n")
        for filename in ("vep.vcf", "variants.vcf"):
            (self.work / filename).write_text(header)
        for filename in ("annotsv.tsv", "filtered.tsv"):
            (self.work / filename).write_text("AnnotSV_ID\tACMG_class\n")
        self.invoke(ENRICH, "--sample", "SYNTH", "--sex", "0", "--annotsv-no-clinvar", "filtered.tsv")
        with pysam.VariantFile(self.work / "annotations.vcf") as vcf:
            self.assertEqual(list(vcf), [])
            for suffix in ("", "_no_clinvar"):
                self.assertEqual(vcf.header.info["ACMG_class" + suffix].type, "Integer")
                self.assertEqual(vcf.header.info["AnnotSV_ranking_score" + suffix].type, "Float")
                self.assertEqual(vcf.header.info["AnnotSV_ranking_criteria" + suffix].type, "String")

    @unittest.skipIf(pysam is None, "VCF round trip requires pysam")
    def test_join_by_allele_with_reordered_reports(self):
        header = ('##fileformat=VCFv4.2\n##contig=<ID=1,length=5000>\n'
                  '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
                  '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        body = ("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH\n"
                "1\t100\ta\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=200\tGT\t0/1\n"
                "1\t100\tb\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=300\tGT\t0/1\n")
        (self.work / "variants.vcf").write_text(header + body)
        csq = '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: SYMBOL|Consequence|gnomad_AF">\n'
        (self.work / "vep.vcf").write_text(header + csq + body.replace("\tGT\t", ";CSQ=GENE|deletion|\tGT\t"))
        columns = ("SV_chrom\tSV_start\tSV_end\tSV_type\tID\tREF\tALT\tACMG_class\t"
                   "AnnotSV_ranking_score\tAnnotSV_ranking_criteria\n")
        criteria = "1A (+0.00);2A (cf P_loss_source, +1.00)"
        a = f"1\t100\t200\tDEL\ta\tN\t<DEL>\t5\t1.0\t{criteria}\n"
        b = f"1\t100\t300\tDEL\tb\tN\t<DEL>\t5\t1.0\t{criteria}\n"
        (self.work / "annotsv.tsv").write_text(columns + a + b)
        args = ("--sample", "SYNTH", "--sex", "0")
        self.invoke(ENRICH, *args)
        with pysam.VariantFile(self.work / "annotations.vcf") as vcf:
            self.assertNotIn("ACMG_class_no_clinvar", vcf.header.info)
            self.assertNotIn("AnnotSV_ranking_score", vcf.header.info)
            self.assertEqual(next(vcf).info["ACMG_class"], 5)

        alternate = self.work / "filtered.tsv"
        alternate.write_text(columns + b + "1\t100\t200\tDEL\ta\tN\t<DEL>\t3\t0\t1A (+0.00)\n")
        self.invoke(ENRICH, *args, "--annotsv-no-clinvar", alternate)
        with pysam.VariantFile(self.work / "annotations.vcf") as vcf:
            first, second = list(vcf)
            self.assertEqual(first.info["ACMG_class"], 5)
            self.assertEqual(first.info["ACMG_class_no_clinvar"], 3)
            self.assertEqual(first.info["AnnotSV_ranking_score_no_clinvar"], 0)
            self.assertEqual(unquote(first.info["AnnotSV_ranking_criteria"]), criteria)
            self.assertEqual(second.info["ACMG_class_no_clinvar"], 5)
        alternate.write_text(columns + b)
        failed = self.invoke(ENRICH, *args, "--annotsv-no-clinvar", alternate, check=False)
        self.assertIn("Only one AnnotSV report classified allele", failed.stderr)

    @unittest.skipUnless(importlib.util.find_spec("genmod"), "model preparation requires GENMOD")
    def test_scoring_switch_is_independent_of_dbvar(self):
        shutil.copyfile(ROOT / "pipelines/sv-annotate/assets/sv_rank_model_v5.3.ini", self.work / "source.ini")
        settings = {"label": "filtered", "source": "source.ini", "annotsv_exclude_clinvar": True}
        for disabled in ([], ["Clinical_significance"], ["Annot_sv"]):
            settings["disable_categories"] = disabled
            (self.work / "settings.json").write_text(json.dumps({
                "model": settings, "resources": {"population_frequency_info": []},
            }))
            result = self.invoke(MODEL, check="Annot_sv" not in disabled)
            if "Annot_sv" in disabled:
                self.assertIn("requires an active Annot_sv rule", result.stderr)
                continue
            model = json.loads((self.work / "model.json").read_text())
            keys = {rule["info_key"] for rule in model["rules"]}
            self.assertIn("ACMG_class_no_clinvar", keys)
            self.assertNotIn("ACMG_class", keys)
            self.assertEqual("dbVar_status" in keys, "Clinical_significance" not in disabled)
