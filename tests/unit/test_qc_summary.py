"""Unit tests for bin/qc_summary.py: every gate passes on consistent inputs and fails on a mutated one."""

import copy
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import qc_summary as qs

TG = {
    "trim_galore_version": "2.3.0",
    "read_number": 1,
    "parameters": {
        "adapters": [{"name": "Illumina", "sequence": "AGATCGGAAGAGC"}],
        "poly_g": False,
        "clip_r1": None,
        "clip_r2": 15,
        "three_prime_clip_r1": 10,
        "three_prime_clip_r2": None,
    },
    "read_processing": {"reads_written": 990},
    "poly_g_trimming": {"reads_trimmed": 0, "bases_removed": 0},
    "pair_validation": {"pairs_analyzed": 1000, "pairs_removed": 10},
}


def flagstat(total, primary, read1, read2):
    return "\n".join(
        [
            "%d + 0 in total (QC-passed reads + QC-failed reads)" % total,
            "%d + 0 primary" % primary,
            "%d + 0 secondary" % (total - primary),
            "0 + 0 supplementary",
            "%d + 0 mapped (99.00%% : N/A)" % primary,
            "%d + 0 paired in sequencing" % primary,
            "%d + 0 read1" % read1,
            "%d + 0 read2" % read2,
        ]
    ) + "\n"


class Fixture:
    def __init__(self, d):
        self.d = d
        self.r1 = copy.deepcopy(TG)
        self.r2 = copy.deepcopy(TG)
        self.r2["read_number"] = 2
        self.aligned = flagstat(2000, 1980, 990, 990)
        self.final = flagstat(1940, 1940, 970, 970)
        self.filter = {
            "primary_records": "1980",
            "pass2_records_processed": "2000",
            "pass2_records_filter_rejected": "60",
            "removed_primary_records": "40",
            "mapped_primary": "1960",
            "mapped_primary_missing_as": "0",
            "mapped_primary_missing_xs": "0",
            "mapped_primary_missing_yd": "0",
            "check_removed_primary_equals_twice_dropped": "PASS (observed 40, expected 40)",
        }
        self.cram = [("main", "PASS"), ("removed", "PASS")]
        self.calls = [("phage_lambda", "CpG", 5), ("phage_lambda", "CHG", 5), ("phage_lambda", "CHH", 5), ("toy_decoy", "CpG", 3)]
        self.contigs = [("phage_lambda", "spike-in"), ("toy_decoy", "assembled-molecule"), ("chrY", "assembled-molecule")]
        self.idx = [("phage_lambda", 48502, 100, 0), ("toy_decoy", 2000, 50, 0), ("chrY", 100, 5, 0)]
        self.calls_skip = "chrY"

    def write(self):
        d = self.d
        paths = {}

        def w(name, text):
            p = os.path.join(d, name)
            with open(p, "w") as fh:
                fh.write(text)
            paths[name] = p
            return p

        w("r1.json", json.dumps(self.r1))
        w("r2.json", json.dumps(self.r2))
        w("aligned.flagstat", self.aligned)
        w("final.flagstat", self.final)
        w("filter.tsv", "metric\tvalue\n" + "".join("%s\t%s\n" % kv for kv in self.filter.items()))
        w("cram.tsv", "label\tstatus\tfirst_problem\n" + "".join("%s\t%s\t\n" % r for r in self.cram))
        w("calls.tsv", "contig\tcontext\tlines\tmethylated\tunmethylated\tcalls\n" + "".join("%s\t%s\t1\t0\t%d\t%d\n" % (c, x, n, n) for c, x, n in self.calls))
        w("contigs.tsv", "name\tlength\trole\n" + "".join("%s\t1\t%s\n" % r for r in self.contigs))
        w("idx.tsv", "".join("%s\t%d\t%d\t%d\n" % r for r in self.idx))
        return [
            "--sample", "AA1",
            "--tg-r1-json", paths["r1.json"],
            "--tg-r2-json", paths["r2.json"],
            "--clip-r2", "15",
            "--three-prime-clip-r1", "10",
            "--aligned-flagstat", paths["aligned.flagstat"],
            "--final-flagstat", paths["final.flagstat"],
            "--final-idxstats", paths["idx.tsv"],
            "--filter-counts", paths["filter.tsv"],
            "--cram-check", paths["cram.tsv"],
            "--contig-calls", paths["calls.tsv"],
            "--contigs", paths["contigs.tsv"],
            "--calls-skip", self.calls_skip,
            "--out", os.path.join(d, "out.tsv"),
        ]


class Gates(unittest.TestCase):
    def run_fixture(self, mutate=None):
        with tempfile.TemporaryDirectory() as d:
            f = Fixture(d)
            if mutate:
                mutate(f)
            args = f.write()
            try:
                qs.main(args)
                code = 0
            except SystemExit as exc:
                code = exc.code
            text = Path(os.path.join(d, "out.tsv")).read_text() if os.path.exists(os.path.join(d, "out.tsv")) else ""
            return code, text

    def test_consistent_inputs_pass(self):
        code, text = self.run_fixture()
        self.assertEqual(code, 0, text)
        self.assertNotIn("\tFAIL\t", text)
        self.assertIn("trim_r1_poly_g_enabled\tINFO\tFalse", text)
        self.assertIn("trim_r2_poly_g_bases_removed\tINFO\t0", text)
        self.assertIn("filter_mapped_primary_have_xs\tPASS\t0\t0", text)
        self.assertNotIn("calls_CpG_on_chrY", text)

    def test_contig_left_out_of_calls_skip_is_checked(self):
        self.assert_fails(lambda f: setattr(f, "calls_skip", ""), "calls_CpG_on_chrY")

    def test_mapped_record_without_as(self):
        self.assert_fails(lambda f: f.filter.update(mapped_primary_missing_as="2"), "filter_mapped_primary_have_as")

    def test_mapped_record_without_xs(self):
        self.assert_fails(lambda f: f.filter.update(mapped_primary_missing_xs="1"), "filter_mapped_primary_have_xs")

    def test_missing_yd_is_information_only(self):
        code, text = self.run_fixture(lambda f: f.filter.update(mapped_primary_missing_yd="5"))
        self.assertEqual(code, 0, text)
        self.assertIn("filter_mapped_primary_missing_yd\tINFO\t5", text)

    def test_filter_counts_without_tag_counts_stop(self):
        def m(f):
            del f.filter["mapped_primary_missing_xs"]
        code, _text = self.run_fixture(m)
        self.assertNotEqual(code, 0)

    def assert_fails(self, mutate, gate):
        code, text = self.run_fixture(mutate)
        self.assertNotEqual(code, 0)
        failed = [line.split("\t")[0] for line in text.splitlines() if "\tFAIL\t" in line]
        self.assertIn(gate, failed, text)

    def test_pair_validation_mismatch(self):
        self.assert_fails(lambda f: f.r2["pair_validation"].update(pairs_removed=11), "trim_pair_validation_equal_in_both_reports")

    def test_reads_written_differs_from_pairs_written(self):
        self.assert_fails(lambda f: f.r2["read_processing"].update(reads_written=991), "trim_r2_reads_written_equals_pairs_written")

    def test_clip_r2_mismatch(self):
        self.assert_fails(lambda f: f.r1["parameters"].update(clip_r2=10), "trim_r1_clip_r2")

    def test_three_prime_clip_mismatch(self):
        self.assert_fails(lambda f: f.r2["parameters"].update(three_prime_clip_r1=None), "trim_r2_three_prime_clip_r1")

    def test_unexpected_five_prime_r1_clip(self):
        self.assert_fails(lambda f: f.r1["parameters"].update(clip_r1=3), "trim_r1_clip_r1_unset")

    def test_aligner_lost_pairs(self):
        def m(f):
            f.aligned = flagstat(1998, 1978, 989, 989)
        self.assert_fails(m, "aligned_primary_equals_twice_pairs_written")

    def test_read1_differs_from_read2(self):
        def m(f):
            f.aligned = flagstat(2000, 1980, 991, 989)
        self.assert_fails(m, "aligned_read1_equals_read2")

    def test_scan_missed_records(self):
        self.assert_fails(lambda f: f.filter.update(primary_records="1979"), "filter_scan_primary_equals_aligned_primary")

    def test_pass2_missed_records(self):
        self.assert_fails(lambda f: f.filter.update(pass2_records_processed="1999"), "filter_pass2_processed_equals_aligned_total")

    def test_filter_check_failed(self):
        self.assert_fails(lambda f: f.filter.update(check_removed_primary_equals_twice_dropped="FAIL (observed 39, expected 40)"), "filter_check_removed_primary_equals_twice_dropped")

    def test_final_primary_mismatch(self):
        def m(f):
            f.final = flagstat(1940, 1941, 971, 970)
        self.assert_fails(m, "final_primary_equals_aligned_minus_removed")

    def test_cram_failed(self):
        def m(f):
            f.cram = [("main", "FAIL"), ("removed", "PASS")]
        self.assert_fails(m, "cram_main")

    def test_contig_without_calls(self):
        def m(f):
            f.calls = [c for c in f.calls if c[0] != "toy_decoy"]
        self.assert_fails(m, "calls_CpG_on_toy_decoy")

    def test_context_without_calls(self):
        def m(f):
            f.calls = [c for c in f.calls if c[1] != "CHH"]
        self.assert_fails(m, "calls_CHH_total_above_zero")

    def test_calls_on_unknown_contig(self):
        def m(f):
            f.calls = f.calls + [("chrUn_x", "CpG", 1)]
        self.assert_fails(m, "calls_only_on_reference_contigs")

    def test_flagstat_without_primary_line_stops(self):
        def m(f):
            f.aligned = "10 + 0 in total (QC-passed reads + QC-failed reads)\n"
        code, _text = self.run_fixture(m)
        self.assertNotEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
