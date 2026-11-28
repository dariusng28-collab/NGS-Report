"""Unit tests for coverage_report.py. Run with:  python -m unittest -v

They cover the points in the exercise README: gene symbols and several accessions,
aggregation, the report format and sample name, missing genes, malformed rows, the
--threshold option and the failing-exon detail. One test runs the real example sample
and is skipped when the example files are not next to the tests.
"""
import contextlib
import glob
import io
import os
import tempfile
import unittest

import pandas as pd

import coverage_report as cr

HEADER = ("#chromosome\tStartPosition EndPosition\tFullPosition NotUsed\tNotUsed\t"
          "GeneSymbol;Accession\tSize\treadCount\tmeanCoverage\tpercentage30\tsampleName\n")


def row(chrom, start, end, gene, pct, acc="NM_1.1", mean="50"):
    return (f"{chrom}\t{start}\t{end}\t{chrom}-{start}-{end}\t0\t+\t{gene};{acc}\t999\t10\t"
            f"{mean}\t{pct}\t1\n")


class TmpFiles(unittest.TestCase):
    def tmp(self, text):
        fh = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
        fh.write(text)
        fh.close()
        self.addCleanup(os.remove, fh.name)
        return fh.name

    def run_pipeline(self, body, panel, threshold=30):
        loaded = cr.load_sambamba(self.tmp(HEADER + body), threshold)
        summary = cr.summarise(loaded, panel)
        by_gene = summary.results.set_index("gene")
        return loaded, summary, by_gene


class GeneSymbolParsing(unittest.TestCase):
    def test_splits_symbol_and_accession(self):
        gene, accession = cr.split_gene_field(pd.Series(["TTN;NM_003319.4"]))
        self.assertEqual((gene[0], accession[0]), ("TTN", "NM_003319.4"))

    def test_blank_or_dot_symbol_becomes_empty(self):
        genes, _ = cr.split_gene_field(pd.Series([".", "", ";NM_1.1", "  ;NM_1.1"]))
        self.assertEqual(list(genes), ["", "", "", ""])


class Aggregation(TmpFiles):
    def report_for(self, body, panel):
        loaded = cr.load_sambamba(self.tmp(HEADER + body), 30)
        summary = cr.summarise(loaded, panel)
        return summary, cr.render_report("S", "in.txt", 30, len(panel), summary, loaded.skipped)

    def test_one_short_failing_exon_fails_the_gene(self):
        # 19 perfect exons of 1 kb and one 50 bp exon at 99.9%: the weighted
        # mean is ~99.9995%, but the gene must still fail.
        body = "".join(row(1, i * 2000, i * 2000 + 1000, "BIN1", 100) for i in range(19))
        body += row(1, 100000, 100050, "BIN1", 99.9)
        loaded, summary, by_gene = self.run_pipeline(body, ["BIN1"])
        exons = loaded.exons
        lengths = exons["end"] - exons["start"]
        weighted = (exons["pct"] * lengths).sum() / lengths.sum()
        self.assertGreater(weighted, 99.99)
        r = by_gene.loc["BIN1"]
        self.assertEqual((r["status"], r["total"], r["failing"]), ("FAIL", 20, 1))
        self.assertEqual(r["min_pct"], 99.9)
        self.assertEqual(r["worst"], "1:100000-100050")

    def test_all_exons_at_100_pass(self):
        _, _, by_gene = self.run_pipeline(row(1, 1, 100, "X", 100) + row(1, 200, 300, "X", 100), ["X"])
        self.assertEqual(by_gene.loc["X", "status"], "PASS")

    def test_incomplete_gene_keeps_worst_exon_paired_with_measured_minimum(self):
        # Regression test. MinCoverage% (100, measured on 1:100-200) used to be printed
        # next to the coordinates of the unassessable exon 1:300-400.
        body = row(1, 100, 200, "GENEA", 100) + row(1, 300, 400, "GENEA", "NA")
        with self.assertLogs("coverage_report", level="WARNING"):
            summary, report = self.report_for(body, ["GENEA"])
        r = summary.results.set_index("gene").loc["GENEA"]
        self.assertEqual((r["status"], r["min_pct"], r["worst"]), ("INCOMPLETE", 100.0, "1:100-200"))
        self.assertRegex(report, r"GENEA\s+2\s+0\s+100\s+1:100-200\s+INCOMPLETE")
        table_row = next(ln for ln in report.splitlines() if ln.startswith("GENEA") and "INCOMPLETE" in ln)
        self.assertNotIn("1:300-400", table_row)
        # the unassessable interval is still reported, in its own section
        section = report.split("could not be assessed")[1]
        self.assertIn("GENEA", section)
        self.assertIn("1:300-400", section)


class MultipleAccessions(TmpFiles):
    def test_shared_exons_counted_once_and_gene_is_single(self):
        body = (row(2, 100, 200, "TTN", 100, "NM_A.1") + row(2, 100, 200, "TTN", 100, "NM_B.1")
                + row(2, 300, 400, "TTN", 100, "NM_A.1"))
        loaded, _, by_gene = self.run_pipeline(body, ["TTN"])
        self.assertEqual(list(loaded.exons["gene"].unique()), ["TTN"])
        self.assertEqual(len(loaded.exons), 2)
        shared = loaded.exons[loaded.exons["start"] == 100].iloc[0]
        self.assertEqual(shared["accessions"], "NM_A.1,NM_B.1")
        self.assertEqual(by_gene.loc["TTN", "total"], 2)


class MissingGenes(TmpFiles):
    def test_panel_gene_without_rows_is_reported_missing(self):
        _, summary, by_gene = self.run_pipeline(row(1, 100, 200, "AAA", 100), ["AAA", "DYSF"])
        self.assertEqual(by_gene["status"].to_dict(), {"AAA": "PASS", "DYSF": "MISSING"})
        self.assertEqual(summary.off_panel, {})


class MalformedInput(TmpFiles):
    def test_bad_rows_are_skipped_not_fatal(self):
        body = (row(1, 100, 200, "OK", 100)
                + row(1, 300, 400, "BAD", "NA")         # non-numeric
                + row(1, 500, 600, "BAD", "nan")        # float() style parsers accept this
                + row(1, 700, 800, "BAD", "inf")
                + row(1, 900, 1000, "BAD", 120)         # out of range
                + row(1, 100, 200, ".", 100)            # missing symbol
                + "1\t5\t6\n")                          # wrong field count
        with self.assertLogs("coverage_report", level="WARNING") as logs:
            loaded = cr.load_sambamba(self.tmp(HEADER + body), 30)
        self.assertEqual(len(logs.records), 6)
        self.assertEqual(len(loaded.skipped), 6)
        self.assertEqual(list(loaded.exons["gene"]), ["OK"])
        self.assertEqual((loaded.unassessable["gene"] == "BAD").sum(), 4)


class ThresholdOption(TmpFiles):
    def test_threshold_picks_the_matching_depth_column(self):
        header = HEADER.replace("percentage30", "percentage20\tpercentage30")
        line = "1\t100\t200\t1-100-200\t0\t+\tAAA;NM_1.1\t9\t10\t50\t100\t60\t1\n"
        path = self.tmp(header + line)
        for threshold, expected in ((20, "PASS"), (30, "FAIL")):
            with self.subTest(threshold=threshold):
                results = cr.summarise(cr.load_sambamba(path, threshold), ["AAA"]).results
                self.assertEqual(results.loc[0, "status"], expected)


class EndToEnd(TmpFiles):
    def test_report_follows_the_readme_format(self):
        # the exact heading and summary line from the exercise README
        data = self.tmp(HEADER + row(1, 100, 200, "AAA", 100) + row(1, 300, 400, "AAA", 40)
                        + row(2, 100, 200, "BBB", 100))
        panel = self.tmp("AAA\nBBB\nCCC\n")
        out = self.tmp("")
        with contextlib.redirect_stdout(io.StringIO()):          # main() prints the summary
            cr.main(["--input", data, "--genelist", panel, "--output", out, "--sample", "NGS001_01"])
        with open(out) as fh:
            lines = fh.read().splitlines()
        self.assertIn("GeneSymbol  TotalExons  FailingExons  MinCoverage%  "
                      "WorstExon(chr:start-end)  Status", lines)
        self.assertIn("Sample NGS001_01: 2/3 genes below 30x threshold", lines)
        start = next(i for i, ln in enumerate(lines) if ln.startswith("GeneSymbol  TotalExons"))
        table = []
        for line in lines[start + 1:]:                           # rows up to the first blank line
            if not line.strip():
                break
            table.append(line.split())
        self.assertEqual(table, [["CCC", "0", "0", "-", "-", "MISSING"],      # the exact table rows,
                                 ["AAA", "2", "1", "40", "1:300-400", "FAIL"]])  # six columns each
        i = next(i for i, ln in enumerate(lines) if ln.startswith("Failing exon detail"))
        self.assertEqual(lines[i + 2].split()[:3], ["AAA", "1:300-400", "40"])   # item 8: exon + coordinates

    def test_sample_name_from_filename(self):
        self.assertEqual(cr.sample_name("NGS001_01_000001_AB_CDEFGH_S1_R1_001_sambamba_output.txt"),
                         "NGS001_01")
        self.assertEqual(cr.sample_name("NGS001_01_x.sambamba_output.txt"), "NGS001_01")
        self.assertEqual(cr.sample_name("/data/run7.sambamba_output.txt"), "run7")
        self.assertEqual(cr.sample_name("other.txt"), "other")

    def test_provided_sample_gives_known_result(self):
        here = os.path.dirname(os.path.abspath(__file__))
        # the exercise README calls the file "<sample>.sambamba_output.txt", but accept
        # "<sample>_sambamba_output.txt" too
        found = sorted(glob.glob(os.path.join(here, "*sambamba_output.txt")))
        panel = os.path.join(here, "panel_genes.txt")
        if not (found and os.path.exists(panel)):
            self.skipTest("example files not alongside the tests")
        data = found[0]
        with self.assertLogs("coverage_report", level="WARNING") as logs:
            loaded = cr.load_sambamba(data, 30)
        self.assertEqual(len(logs.records), 2)                   # the two odd rows in the example
        summary = cr.summarise(loaded, cr.read_panel(panel))
        results = summary.results
        bad = dict(zip(results["gene"], results["status"]))
        bad = {g: s for g, s in bad.items() if s != "PASS"}
        self.assertEqual(bad, {"DYSF": "MISSING", "BIN1": "FAIL", "FKRP": "FAIL", "LAMA2": "FAIL",
                               "MSTO1": "FAIL", "NEB": "FAIL", "SELENON": "FAIL", "ZC4H2": "FAIL"})
        ttn = results[results["gene"] == "TTN"].iloc[0]
        self.assertEqual((ttn["status"], ttn["total"]), ("PASS", 362))


if __name__ == "__main__":
    unittest.main()
