import csv
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
ID_SCRIPT = ROOT / "modules/local/query_ids/bin/query_ids.py"
REPORT_SCRIPT = ROOT / "bin/sv-giab-rank-report.py"
VCF_HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def variant(pos, identifier, ref, alt, info):
    return "\t".join(("chr1", str(pos), identifier, ref, alt, ".", "PASS", info)) + "\n"


def tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class GiabRankReportTest(unittest.TestCase):
    def test_symbolic_deletion_resolved_using_svlen_needs_verified_query(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            (root / "query.vcf").write_text(
                VCF_HEADER + variant(100, "del", "A", "<DEL>", "SVTYPE=DEL;END=160;SVLEN=-61")
            )
            subprocess.run([sys.executable, ID_SCRIPT, "query.vcf"], cwd=root, check=True)
            bench = root / "benchmark"
            bench.mkdir()
            (bench / "summary.json").write_text('{"TP-comp": 1, "FP": 0}')
            with gzip.open(bench / "fp.vcf.gz", "wt") as stream:
                stream.write(VCF_HEADER)
            (root / "ranked.tsv").write_text(
                "id\tchrom\tpos\trank_score\trank_components\ndel\tchr1\t100\t1\t1\n"
            )
            (root / "report.csv").write_text(
                "callset,model,query_vcf,benchmark,ranked_tsv\n"
                "fixture,lund,query.vcf,benchmark,ranked.tsv\n"
            )
            command = [sys.executable, REPORT_SCRIPT, "--input", "report.csv", "--outdir", "report"]
            for length in (62, 63):
                with gzip.open(bench / "tp-comp.vcf.gz", "wt") as stream:
                    stream.write(VCF_HEADER + variant(100, "del", "A" * length, "A", "SVTYPE=DEL"))
                result = subprocess.run(command, cwd=root, capture_output=True, text=True)
                if length == 62:
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(tsv(root / "report/giab_rank_alleles.tsv")[0]["giab_outcome"], "TP")
                else:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("chr1:100", result.stderr)
            with gzip.open(bench / "tp-comp.vcf.gz", "wt") as stream:
                stream.write(VCF_HEADER + variant(100, "del", "A" * 62, "A", "SVTYPE=DEL"))
            (root / "query_identity.json").unlink()
            result = subprocess.run(command, cwd=root, capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Benchmark alleles disagree", result.stderr)

    def test_allele_ids_survive_symbolic_deletion_resolution_and_position_ties(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            deletion = variant(100, ".", "A", "<DEL>", "SVTYPE=DEL;END=160")
            insertion_a = variant(200, "repeated", "A", "A" + "C" * 50, "SVTYPE=INS;SVLEN=50")
            insertion_b = variant(200, "repeated", "A", "A" + "G" * 50, "SVTYPE=INS;SVLEN=50")
            inversion = variant(300, "ANN_1", "A", "<INV>", "SVTYPE=INV;END=400")
            query = VCF_HEADER + deletion + insertion_a + insertion_b + inversion
            (root / "query.vcf").write_text(query)
            with gzip.open(root / "query.vcf.gz", "wt") as stream:
                stream.write(query)
            for name in ("query.vcf", "query.vcf.gz"):
                subprocess.run([sys.executable, ID_SCRIPT, name], cwd=root, check=True)
                self.assertEqual([row["id"] for row in tsv(root / "query_ids.tsv")],
                                 ["ANN_1_", "ANN_2", "ANN_3", "ANN_1"])
                if name == "query.vcf":
                    normalized = (root / "query.ids.vcf").read_bytes()
                else:
                    self.assertEqual((root / "query.ids.vcf").read_bytes(), normalized)

            bench = root / "benchmark"
            bench.mkdir()
            (bench / "summary.json").write_text(json.dumps({"TP-comp": 2, "FP": 1}))
            resolved = variant(100, "ANN_1_", "A" * 61, "A", "SVTYPE=DEL;SVLEN=-60")
            for name, calls in (("tp-comp", resolved + insertion_a.replace("repeated", "ANN_2")),
                                ("fp", insertion_b.replace("repeated", "ANN_3"))):
                with gzip.open(bench / f"{name}.vcf.gz", "wt") as stream:
                    stream.write(VCF_HEADER + calls)

            (root / "ranked.tsv").write_text(
                "id\tchrom\tpos\trank_score\trank_components\tcategory:length\n"
                "ANN_1_\tchr1\t100\t3\t3\t3\nANN_2\tchr1\t200\t3\t3\t3\n"
            )
            (root / "report.csv").write_text(
                "callset,model,query_vcf,benchmark,ranked_tsv\n"
                "fixture,lund,query.vcf,benchmark,ranked.tsv\n"
            )
            command = [sys.executable, REPORT_SCRIPT, "--input", "report.csv", "--outdir", "report", "--top-k", "1"]
            subprocess.run(command, cwd=root, check=True)
            alleles = {row["id"]: row for row in tsv(root / "report/giab_rank_alleles.tsv")}
            for identifier in ("ANN_1_", "ANN_2"):
                row = alleles[identifier]
                self.assertEqual((row["giab_outcome"], row["rank_min"], row["rank_max"]), ("TP", "1", "2"))
                self.assertEqual(json.loads(row["category_scores"]), {"length": 3})
            self.assertEqual((alleles["ANN_3"]["giab_outcome"], alleles["ANN_3"]["rank_score"]), ("FP", ""))
            self.assertEqual(alleles["ANN_1"]["giab_outcome"], "unassessed")

            (root / "query.vcf").write_text(query.replace("##fileformat", '##source=changed\n##fileformat'))
            changed = subprocess.run(command, cwd=root, capture_output=True, text=True)
            self.assertNotEqual(changed.returncode, 0)
            self.assertIn("Benchmark query checksum differs", changed.stderr)


if __name__ == "__main__":
    unittest.main()
