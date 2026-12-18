"""Unit tests for bin/compare_alignments.py on synthetic name-sorted records."""

import gzip
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import compare_alignments as ca
import emseq_sam
import fragment_filter as ff


def rec(name, flag, rname=b"toy_decoy", pos=100, mapq=b"60", cigar=b"10M", rnext=b"=", seq=b"ACGTACGTAC", tags=b"AS:i:10\tXS:i:0"):
    return b"\t".join([name, str(flag).encode(), rname, str(pos).encode(), mapq, cigar, rnext, b"1", b"0", seq, b"I" * len(seq), tags])


def pair(name, pos1=100, pos2=200, flag1=99, flag2=147, **kw):
    return [rec(name, flag1, pos=pos1, **kw), rec(name, flag2, pos=pos2, **kw)]


class Compare(unittest.TestCase):
    def test_identical_streams(self):
        g = pair(b"a") + pair(b"b")
        c = pair(b"a") + pair(b"b")
        gs, cs = ca.PairStats(), ca.PairStats()
        r = ca.compare(g, c, {}, gs, cs)
        self.assertEqual(r["records_compared"], 4)
        self.assertEqual(r["same_position"], 4)
        self.assertEqual(r["names_gpu_only"] + r["names_cpu_only"] + r["names_missing_a_mate"], 0)
        self.assertEqual(gs.records, 4)
        self.assertEqual(gs.proper, 2)

    def test_moved_mate_and_missing_name(self):
        g = pair(b"a") + pair(b"b") + pair(b"c")
        c = pair(b"a", pos2=900) + pair(b"c")
        r = ca.compare(g, c, {}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["names_gpu_only"], 1)
        self.assertEqual(r["records_compared"], 4)
        self.assertEqual(r["same_position"], 3)

    def test_both_unmapped_counts_as_same(self):
        g = [rec(b"a", 77, rname=b"*", pos=0, cigar=b"*"), rec(b"a", 141, rname=b"*", pos=0, cigar=b"*")]
        c = [rec(b"a", 77, rname=b"*", pos=0, cigar=b"*"), rec(b"a", 141, rname=b"*", pos=0, cigar=b"*")]
        r = ca.compare(g, c, {}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["same_position"], 2)

    def test_strand_change_is_a_different_position(self):
        g = pair(b"a")
        c = [rec(b"a", 99 & ~0x20 | 0x10, pos=100), rec(b"a", 147, pos=200)]
        r = ca.compare(g, c, {}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["same_position"], 1)

    def test_orientation_check(self):
        read = b"TTTTTGGGCA"
        rev = read.translate(ca.COMP)[::-1]
        g = [rec(b"a", 99, seq=b"ACGTACGTAC"), rec(b"a", 147, seq=rev)]
        c = [rec(b"a", 99, seq=b"ACGTACGTAC"), rec(b"a", 163, seq=read)]
        r = ca.compare(g, c, {b"a": read}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["orientation_checked_gpu"], 1)
        self.assertEqual(r["orientation_mismatch_gpu"], 0)
        self.assertEqual(r["orientation_mismatch_cpu"], 0)
        r = ca.compare(g, c, {b"a": b"AAAAAAAAAA"}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["orientation_mismatch_gpu"], 1)

    def test_unmapped_r2_with_reverse_flag_keeps_read_orientation(self):
        read = b"GGGGGGGGGT"
        g = [rec(b"a", 83, seq=b"ACGTACGTAC"), rec(b"a", 1 | 4 | 16 | 32 | 128, rname=b"toy_decoy", cigar=b"*", seq=read)]
        c = [rec(b"a", 83, seq=b"ACGTACGTAC"), rec(b"a", 1 | 4 | 16 | 32 | 128, rname=b"toy_decoy", cigar=b"*", seq=read.translate(ca.COMP)[::-1])]
        r = ca.compare(g, c, {b"a": read}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["orientation_mismatch_gpu"] + r["orientation_mismatch_cpu"], 0)
        self.assertEqual(r["unmapped_reverse_flag_seq_as_read_gpu"], 1)
        self.assertEqual(r["unmapped_reverse_flag_seq_as_read_cpu"], 0)
        r = ca.compare(g, c, {b"a": b"AAAAAAAAAA"}, ca.PairStats(), ca.PairStats())
        self.assertEqual(r["orientation_mismatch_gpu"], 1)

    def test_unsorted_input_stops(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            list(ca.group_by_name(pair(b"b") + pair(b"a")))

    def test_duplicate_read_number_stops(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            list(ca.group_by_name([rec(b"a", 99), rec(b"a", 99)]))

    def test_secondary_records_are_skipped(self):
        groups = list(ca.group_by_name(pair(b"a") + [rec(b"a", 99 | 0x100)]))
        self.assertEqual(len(groups), 1)

    def test_pair_stats(self):
        s = ca.PairStats()
        for f in [rec(b"a", 97, rnext=b"chr2"), rec(b"a", 145, rnext=b"toy_decoy")]:
            s.add(f.split(b"\t", 11))
        for f in [rec(b"b", 0x1 | 0x8 | 0x40, tags=b"AS:i:3"), rec(b"b", 0x1 | 0x4 | 0x80, tags=b"")]:
            s.add(f.split(b"\t", 11))
        rows = dict(s.rows("x"))
        self.assertEqual(rows["x_pairs"], 2)
        self.assertEqual(rows["x_mate_on_other_contig_share"], "0.500000")
        self.assertEqual(rows["x_singleton_pairs_share"], "0.500000")
        self.assertEqual(rows["x_properly_paired_share"], "0.000000")
        self.assertEqual(rows["x_xs_present_share_of_mapped"], "0.666667")


class ThreeWay(unittest.TestCase):
    def moved(self, name):
        return pair(name, pos2=900, flag1=97, flag2=145)

    def run3(self, g, k, u, rules=None):
        gs, cs, us = ca.PairStats(), ca.PairStats(), ca.PairStats()
        return ca.compare(g, k, {}, gs, cs, u, us, rules), gs, cs

    def test_gpu_following_u17_on_the_u_sensitive_records(self):
        r, _gs, _cs = self.run3(self.moved(b"a") + pair(b"b"), self.moved(b"a") + pair(b"b"), pair(b"a") + pair(b"b"))
        self.assertEqual(r["u_sensitive_records"], 2)
        self.assertEqual(r["u_sensitive_gpu_as_u17"], 2)
        self.assertEqual(r["u_sensitive_gpu_as_u100"], 0)
        self.assertEqual(r["names_u100_differ"], 0)

    def test_gpu_following_u100_on_the_u_sensitive_records(self):
        r, _gs, _cs = self.run3(pair(b"a") + pair(b"b"), self.moved(b"a") + pair(b"b"), pair(b"a") + pair(b"b"))
        self.assertEqual(r["u_sensitive_records"], 2)
        self.assertEqual(r["u_sensitive_gpu_as_u17"], 0)
        self.assertEqual(r["u_sensitive_gpu_as_u100"], 2)

    def test_a_name_missing_from_the_u100_run(self):
        r, _gs, _cs = self.run3(pair(b"a") + pair(b"b"), pair(b"a") + pair(b"b"), pair(b"a"))
        self.assertEqual(r["names_u100_differ"], 1)

    def test_tag_values_compared_on_mapped_records(self):
        g = pair(b"a", tags=b"AS:i:10\tXS:i:0\tYD:Z:f") + pair(b"b", tags=b"AS:i:9\tXS:i:0\tYD:Z:f")
        k = pair(b"a", tags=b"AS:i:10\tXS:i:0\tYD:Z:f") + pair(b"b", tags=b"AS:i:10\tXS:i:3\tYD:Z:r")
        r, gs, _cs = self.run3(g, k, k)
        self.assertEqual(r["records_both_mapped"], 4)
        self.assertEqual((r["same_as"], r["same_xs"], r["same_yd"]), (2, 2, 2))
        self.assertEqual(gs.with_yd, 4)

    def test_filter_decisions_per_name(self):
        rules = ff.Rules(0, "0.90", 10)
        g = pair(b"a", tags=b"AS:i:10\tXS:i:20") + pair(b"b") + pair(b"c", tags=b"AS:i:10\tXS:i:20")
        k = pair(b"a") + pair(b"b") + pair(b"c", tags=b"AS:i:10\tXS:i:30")
        r, _gs, _cs = self.run3(g, k, k, rules)
        self.assertEqual((r["filter_drop_both"], r["filter_drop_gpu_only"], r["filter_drop_cpu_only"], r["filter_keep_both"]), (1, 1, 0, 1))


class Judge(unittest.TestCase):
    def counts(self, g, k, u):
        gs, cs = ca.PairStats(), ca.PairStats()
        return ca.compare(g, k, {}, gs, cs, u, ca.PairStats()), gs, cs

    def sensitive_case(self, gpu_tags=b"AS:i:10\tXS:i:0"):
        moved = pair(b"a", pos2=900, flag1=97, flag2=145)
        g = pair(b"a", pos2=900, flag1=97, flag2=145, tags=gpu_tags) + [rec(b"b%03d" % i, f, pos=p, tags=gpu_tags) for i in range(100) for f, p in ((99, 100), (147, 200))]
        k = moved + [rec(b"b%03d" % i, f, pos=p) for i in range(100) for f, p in ((99, 100), (147, 200))]
        u = pair(b"a") + [rec(b"b%03d" % i, f, pos=p) for i in range(100) for f, p in ((99, 100), (147, 200))]
        return self.counts(g, k, u)

    def test_pass_with_the_threshold(self):
        c, gs, cs = self.sensitive_case()
        verdict, checks = ca.judge(c, gs, cs, 0.99, 0.9)
        self.assertEqual(verdict, "PASS", checks)

    def test_open_without_the_threshold(self):
        c, gs, cs = self.sensitive_case()
        verdict, checks = ca.judge(c, gs, cs, 0.99, None)
        self.assertEqual(verdict, "OPEN")
        self.assertIn(("check_u17_applied", "OPEN"), [(n, s) for n, s, _d in checks])

    def test_fail_when_no_record_depends_on_u(self):
        c, gs, cs = self.counts(pair(b"a"), pair(b"a"), pair(b"a"))
        verdict, checks = ca.judge(c, gs, cs, 0.99, 0.9)
        self.assertEqual(verdict, "FAIL")
        self.assertIn(("check_u17_applied", "FAIL"), [(n, s) for n, s, _d in checks])

    def test_fail_when_gpu_follows_u100(self):
        moved = pair(b"a", pos2=900, flag1=97, flag2=145)
        rest = [rec(b"b%03d" % i, f, pos=p) for i in range(100) for f, p in ((99, 100), (147, 200))]
        c, gs, cs = self.counts(pair(b"a") + rest, moved + rest, pair(b"a") + rest)
        verdict, _checks = ca.judge(c, gs, cs, 0.98, 0.9)
        self.assertEqual(verdict, "FAIL")

    def test_fail_when_gpu_lacks_xs(self):
        c, gs, cs = self.sensitive_case(gpu_tags=b"AS:i:10")
        verdict, checks = ca.judge(c, gs, cs, 0.99, 0.9)
        self.assertEqual(verdict, "FAIL")
        self.assertIn(("check_as_xs_present", "FAIL"), [(n, s) for n, s, _d in checks])

    def test_fail_on_low_same_position_share(self):
        c, gs, cs = self.sensitive_case()
        verdict, _checks = ca.judge(c, gs, cs, 1.0, 0.9)
        self.assertEqual(verdict, "PASS")
        c, gs, cs = self.counts(pair(b"a", pos2=900, flag1=97, flag2=145), pair(b"a"), pair(b"a", pos2=900, flag1=97, flag2=145))
        verdict, _checks = ca.judge(c, gs, cs, 0.99, 0.0)
        self.assertEqual(verdict, "FAIL")


class FastqSync(unittest.TestCase):
    def write(self, path, names):
        with gzip.open(path, "wt") as fh:
            for n in names:
                fh.write("@%s\nACGT\n+\nIIII\n" % n)

    def test_same_names_pass(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = os.path.join(d, "a.gz"), os.path.join(d, "b.gz")
            self.write(a, ["r1 1:N:0:A", "r2/1"])
            self.write(b, ["r1 2:N:0:A", "r2/2"])
            ca.main(["fastq-sync", "--r1", a, "--r2", b])

    def test_different_names_stop(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = os.path.join(d, "a.gz"), os.path.join(d, "b.gz")
            self.write(a, ["r1", "r2"])
            self.write(b, ["r1", "r3"])
            with self.assertRaises(SystemExit):
                ca.main(["fastq-sync", "--r1", a, "--r2", b])

    def test_different_lengths_stop(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = os.path.join(d, "a.gz"), os.path.join(d, "b.gz")
            self.write(a, ["r1", "r2"])
            self.write(b, ["r1"])
            with self.assertRaises(SystemExit):
                ca.main(["fastq-sync", "--r1", a, "--r2", b])


if __name__ == "__main__":
    unittest.main()
