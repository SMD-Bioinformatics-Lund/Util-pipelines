import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from modules.local.population.bin.contig_aliases import align_query, match_contigs


class ContigAliasTest(unittest.TestCase):
    def test_query_matches_an_export_without_contig_declarations(self):
        header = "##fileformat=VCFv4.2\n"
        columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        fields = "\t1000\tfixture\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=1500\n"
        with TemporaryDirectory() as work:
            query = Path(work) / "query.vcf"
            database = Path(work) / "cohort.vcf"
            query.write_text(header + "##contig=<ID=chr1,length=10000>\n" + columns + "chr1" + fields)
            database.write_text(header + columns + "1" + fields)
            output = io.StringIO()
            align_query(query, database, output)

        self.assertEqual(output.getvalue(), header + "##contig=<ID=1,length=10000>\n" + columns + "1" + fields)

    def test_aliases_must_be_unambiguous(self):
        self.assertEqual(match_contigs(["1", "MT"], ["chr1", "chrM"]), {"1": "chr1", "MT": "chrM"})
        with self.assertRaisesRegex(ValueError, "Ambiguous chromosome alias"):
            match_contigs(["1", "chr1"], ["chr1"])


if __name__ == "__main__":
    unittest.main()
