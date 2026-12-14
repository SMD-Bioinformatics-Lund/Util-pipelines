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

    def test_dbvar_filter_preserves_other_sources_and_prevents_reimport(self):
        loss = self.database()
        gain = self.work / "annotations/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/benign_Gain_SV_GRCh38.sorted.bed"
        loss.write_text(loss.read_text() + "1\t10\t90\t\t\tdbVar:nssv1;nssv2\t1:10-90\n"
                        "1\t10\t90\t\t\tmorbid:GENE\t1:10-90\n")
        gain.write_text(gain.read_text() + "1\t10\t90\tdbVar\t1:10-90\t0.01\n"
                        "1\t10\t90\tnsv517662\t1:10-90\t0.02\n")
        (loss.parent / "GRCh38.nr_deletions.pathogenic.tsv.gz").touch()
        (gain.parent / "GRCh38.nr_duplications.common.bed.gz").touch()
        self.invoke(FILTER)
        filtered = self.work / "filtered"
        self.assertIn("dbVar:nssv1;nssv2", next(filtered.rglob(loss.name)).read_text())
        self.assertEqual(len(list(filtered.rglob("GRCh38.nr_*"))), 2)
        filtered.rename(self.work / "clinvar-only")

        self.invoke(FILTER, "--exclude-dbvar")
        self.assertFalse(list(filtered.rglob("*.gz")))
        self.assertIn("dbVar:nssv1;nssv2", loss.read_text())
        self.assertIn("dbVar", gain.read_text())
        self.assertEqual(next(filtered.rglob(loss.name)).read_text().splitlines(), [
            "1\t10\t90\ttrait\t\tHI3:GENE\t1:10-90", "1\t10\t90\t\t\tmorbid:GENE\t1:10-90"])
        self.assertEqual(next(filtered.rglob(gain.name)).read_text().splitlines(), [
            "1\t10\t90\tTS40:GENE\t1:10-90\tTS", "1\t10\t90\tnsv517662\t1:10-90\t0.02"])
        counts = json.loads((self.work / "annotsv.no_clinvar_dbvar.json").read_text())
        self.assertEqual(sum(r["removed_clinvar"] for r in counts.values()), 3)
        self.assertEqual(sum(r["removed_dbvar"] for r in counts.values()), 2)
        self.assertEqual(sum(r["removed"] for r in counts.values()), 5)
        self.assertEqual(next(filtered.rglob("pathogenic_SNVindel*bed")).read_text(), "")

    def test_ambiguous_dbvar_source_fails(self):
        loss = self.database()
        loss.write_text("1\t10\t90\ttrait\t\tdbVar:nssv1;HI3:GENE\t1:10-90\n")
        result = self.invoke(FILTER, "--exclude-dbvar", check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Ambiguous dbVar source", result.stderr)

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

        both = self.work / "both.tsv"
        both.write_text(columns + a + "1\t100\t300\tDEL\tb\tN\t<DEL>\t3\t0\t1A (+0.00)\n")
        self.invoke(ENRICH, *args, "--annotsv-no-clinvar", alternate, "--annotsv-no-clinvar-dbvar", both)
        with pysam.VariantFile(self.work / "annotations.vcf") as vcf:
            first, second = list(vcf)
            self.assertEqual([first.info["ACMG_class" + suffix] for suffix in
                              ("", "_no_clinvar", "_no_clinvar_dbvar")], [5, 3, 5])
            self.assertEqual(second.info["ACMG_class_no_clinvar_dbvar"], 3)
            self.assertEqual(second.info["AnnotSV_ranking_score_no_clinvar_dbvar"], 0)
            self.assertEqual(unquote(second.info["AnnotSV_ranking_criteria_no_clinvar_dbvar"]), "1A (+0.00)")
        # A previous export may already carry the alternate fields.
        old_info = '##INFO=<ID=ACMG_class_no_clinvar_dbvar,Number=1,Type=Integer,Description="Old class">\n'
        (self.work / "variants.vcf").write_text(header + old_info + body.replace("\tGT\t", ";ACMG_class_no_clinvar_dbvar=1\tGT\t"))
        self.invoke(ENRICH, *args, "--annotsv-no-clinvar-dbvar", both)
        with pysam.VariantFile(self.work / "annotations.vcf") as vcf:
            self.assertNotIn("ACMG_class_no_clinvar", vcf.header.info)
            self.assertEqual([row.info["ACMG_class_no_clinvar_dbvar"] for row in vcf], [5, 3])
        self.invoke(ENRICH, *args)
        with pysam.VariantFile(self.work / "annotations.vcf") as vcf:
            self.assertNotIn("ACMG_class_no_clinvar_dbvar", vcf.header.info)
            self.assertEqual([row.info["ACMG_class"] for row in vcf], [5, 5])
        (self.work / "variants.vcf").write_text(header + body)
        for field, value in (("P_loss_source", "dbVar:nssv123"), ("po_B_loss_someG_source", "1:20-35 dbVar"),
                             ("B_loss_source", "CLN:123"), ("P_snvindel_nb", "1")):
            both.write_text(columns.rstrip() + "\t" + field + "\n"
                            + a.rstrip() + "\t" + value + "\n" + b.rstrip() + "\t\n")
            failure = self.invoke(ENRICH, *args, "--annotsv-no-clinvar-dbvar", both, check=False)
            self.assertIn("ClinVar or dbVar evidence remains", failure.stderr)
        both.write_text(columns + a)
        failure = self.invoke(ENRICH, *args, "--annotsv-no-clinvar-dbvar", both, check=False)
        self.assertIn("different allele IDs", failure.stderr)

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

    @unittest.skipUnless(importlib.util.find_spec("genmod"), "model preparation requires GENMOD")
    def test_combined_class_and_separate_dbvar_rule(self):
        shutil.copyfile(ROOT / "pipelines/sv-annotate/assets/sv_rank_model_v5.3.ini", self.work / "source.ini")
        settings = {"label": "combined", "source": "source.ini", "annotsv_exclude_clinvar_dbvar": True}
        for disabled in ([], ["Clinical_significance"]):
            settings["disable_categories"] = disabled
            (self.work / "settings.json").write_text(json.dumps({
                "model": settings, "resources": {"population_frequency_info": []},
            }))
            self.invoke(MODEL)
            model = json.loads((self.work / "model.json").read_text())
            keys = {rule["info_key"] for rule in model["rules"]}
            self.assertTrue(model["annotsv_exclude_clinvar_dbvar"])
            self.assertNotIn("ACMG_class", keys)
            self.assertIn("ACMG_class_no_clinvar_dbvar", keys)
            self.assertEqual("dbVar_status" in keys, not disabled)
        settings["annotsv_exclude_clinvar"] = True
        (self.work / "settings.json").write_text(json.dumps({"model": settings, "resources": {}}))
        self.assertIn("only one filtered AnnotSV class", self.invoke(MODEL, check=False).stderr)
