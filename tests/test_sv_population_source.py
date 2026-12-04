import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

try:
    import pysam
except ImportError:
    pysam = None


ROOT = Path(__file__).resolve().parents[1]
PREPARE = ROOT / "modules/local/population/bin/population.py"
RESOURCES = ROOT / "pipelines/sv-annotate/assets/resources.hopper-nallo.json"


@unittest.skipIf(pysam is None, "population preparation requires pysam")
class PopulationSourceTest(unittest.TestCase):
    def prepare(self, declared, end, use_hopper_setting=True):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        work = Path(temporary.name)
        sources = json.loads(RESOURCES.read_text())["population_sources"]
        source = next(entry for entry in sources if entry["id"] == "LOQUSDB_LR")
        del source["vcf"]
        if not use_hopper_setting:
            source.pop("contig_length_kind", None)
        (work / "source.json").write_text(json.dumps(source))
        (work / "reference.fa.fai").write_text("chr1\t1000\t6\t60\t61\n")
        vcf = (
            "##fileformat=VCFv4.2\n"
            f"##contig=<ID=1,length={declared}>\n"
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
            '##INFO=<ID=Frq,Number=1,Type=Float,Description="Case frequency">\n'
            '##INFO=<ID=Obs,Number=1,Type=Integer,Description="Observations">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            f"1\t800\t.\tA\t<DEL>\t.\tPASS\tEND={end};Frq=0.25;Obs=2\n"
        )
        with pysam.BGZFile(str(work / "snapshot.vcf"), "w") as snapshot:
            snapshot.write(vcf.encode())
        result = subprocess.run([sys.executable, PREPARE, "prepare-source", "--config", "source.json"],
                                cwd=work, capture_output=True, text=True)
        return result, work / source["id"]

    def test_loqus_observed_max_and_chr_alias_use_fasta_length(self):
        result, bundle = self.prepare(declared=850, end=980)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("idx_find_and_load", result.stderr)
        with (bundle / "alleles.vcf.gz").open("rb") as stream, pysam.VariantFile(stream) as alleles:
            self.assertEqual(alleles.header.contigs["chr1"].length, 1000)
            self.assertEqual([(rec.contig, rec.pos, rec.stop) for rec in alleles], [("chr1", 800, 980)])

    def test_reference_length_is_strict_by_default(self):
        result, _ = self.prepare(declared=850, end=900, use_hopper_setting=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("VCF 1 length=850 (reference)", result.stderr)
        self.assertIn("reference FASTA chr1 length=1000", result.stderr)

    def test_loqus_header_and_allele_must_fit_the_reference(self):
        for declared, end, message in [(1001, 900, "VCF 1 length=1001 (observed_max)"),
                                       (850, 1001, "comparison allele 1:800-1001")]:
            with self.subTest(declared=declared, end=end):
                result, _ = self.prepare(declared, end)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertIn("reference FASTA chr1 length=1000", result.stderr)


if __name__ == "__main__":
    unittest.main()
