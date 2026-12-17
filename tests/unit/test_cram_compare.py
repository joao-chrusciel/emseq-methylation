"""Unit tests for the record comparison of bin/cram_compare.py."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import cram_compare as cc
import emseq_sam
import pool_fixtures as pf

BASE = [b"r1", b"99", b"toy_decoy", b"100", b"60", b"10M", b"=", b"150", b"60", b"ACGTACGTAC", b"IIIIIIIIII"]


def rec(tags, fields=None):
    return b"\t".join((fields or BASE) + tags)


class Canonical(unittest.TestCase):
    def test_tag_order_does_not_matter(self):
        a = rec([b"NM:i:0", b"MD:Z:10", b"AS:i:10", b"RG:Z:AA1"])
        b = rec([b"RG:Z:AA1", b"AS:i:10", b"MD:Z:10", b"NM:i:0"])
        self.assertEqual(emseq_sam.canonical_record(a), emseq_sam.canonical_record(b))

    def test_short_line_is_refused(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            emseq_sam.canonical_record(b"r1\t99\tchr1")


class Streams(unittest.TestCase):
    def test_equal_streams(self):
        a = [rec([b"NM:i:0", b"MD:Z:10"]), rec([b"AS:i:3"])]
        b = [rec([b"MD:Z:10", b"NM:i:0"]), rec([b"AS:i:3"])]
        n_a, n_b, first, sa, sb = cc.compare_streams(a, b)
        self.assertEqual((n_a, n_b, first), (2, 2, ""))
        self.assertEqual(sa, sb)

    def test_changed_md_is_found(self):
        n_a, n_b, first, sa, sb = cc.compare_streams([rec([b"MD:Z:10"])], [rec([b"MD:Z:9A0"])])
        self.assertIn("field 12", first)
        self.assertNotEqual(sa, sb)

    def test_changed_flag_is_found(self):
        other = list(BASE)
        other[1] = b"355"
        _n_a, _n_b, first, sa, sb = cc.compare_streams([rec([])], [rec([], other)])
        self.assertIn("field 2", first)
        self.assertNotEqual(sa, sb)

    def test_missing_record_is_found(self):
        n_a, n_b, first, _sa, _sb = cc.compare_streams([rec([]), rec([b"AS:i:1"])], [rec([])])
        self.assertEqual((n_a, n_b), (2, 1))
        self.assertIn("only in the BAM", first)

    def test_extra_record_is_found(self):
        n_a, n_b, first, _sa, _sb = cc.compare_streams([rec([])], [rec([]), rec([b"AS:i:1"])])
        self.assertEqual((n_a, n_b), (1, 2))
        self.assertIn("only in the CRAM", first)

    def test_extra_tag_is_found(self):
        _n_a, _n_b, first, sa, sb = cc.compare_streams([rec([b"AS:i:1"])], [rec([b"AS:i:1", b"XS:i:0"])])
        self.assertTrue(first)
        self.assertNotEqual(sa, sb)


CONTIGS = [("chrA", 1000), ("chrB", 1000), ("chrC", 1000)]
TAGS = ["NM:i:0", "MD:Z:10", "AS:i:10", "RG:Z:AA1"]


def pair_files(folder, prefix, contigs_with_records):
    recs = []
    for name in contigs_with_records:
        for k in range(4):
            recs.append(pf.record("%s_%s%d" % (prefix, name, k), 99 if k % 2 == 0 else 147, name, 100 + 20 * k, "ACGTACGTAC", TAGS))
    recs.append(pf.record(prefix + "_u0", 77, "*", 0, "ACGTACGTAC", ["RG:Z:AA1"], rnext="*", pnext=0))
    recs.append(pf.record(prefix + "_u0", 141, "*", 0, "ACGTACGTAC", ["RG:Z:AA1"], rnext="*", pnext=0))
    reordered = []
    for r in recs:
        f = r.split("\t")
        reordered.append("\t".join(f[:11] + list(reversed(f[11:]))))
    bam = os.path.join(folder, prefix + ".bam.sam")
    cram = os.path.join(folder, prefix + ".cram.sam")
    pf.write_sam(bam, CONTIGS, recs, ["@RG\tID:AA1\tSM:AA1", "@PG\tID:samtools\tPN:samtools"])
    pf.write_sam(cram, CONTIGS, reordered, ["@RG\tID:AA1\tSM:AA1", "@PG\tID:samtools.1\tPN:samtools"], "\tM5:0123\tUR:/refs/toy.fa")
    return bam, cram


class ParallelCompare(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.main = pair_files(self.d, "main", ["chrA", "chrB", "chrC"])
        self.removed = pair_files(self.d, "removed", ["chrB"])
        self.samtools = pf.fake_samtools_path(self.d)

    def tearDown(self):
        self.tmp.cleanup()

    def args(self, threads, out):
        return ["--ref", os.path.join(self.d, "toy.fa"), "--threads", threads, "--samtools", self.samtools,
                "--pair", "main", self.main[0], self.main[1], "--pair", "removed", self.removed[0], self.removed[1], "--out", out]

    def test_parallel_and_single_worker_write_identical_files(self):
        got = {}
        for threads in (1, 3):
            out = os.path.join(self.d, "t%d.tsv" % threads)
            rc, err, _dt = pf.run_script("cram_compare", self.args(threads, out), env={"FAKE_SAMTOOLS_DELAY": "chrA:0.8"})
            self.assertEqual(rc, 0, err)
            self.assertNotIn("Warning", err)
            self.assertEqual(pf.fork_threads(err), ["1"] * (2 * threads), err)
            self.assertEqual(pf.fork_main(err), ["1"] * (2 * threads), err)
            got[threads] = Path(out).read_bytes()
        self.assertEqual(got[1], got[3])
        rows = [line.split("\t") for line in got[3].decode().splitlines()]
        self.assertEqual([(r[0], r[3], r[4], r[5], r[8]) for r in rows[1:]], [("main", "14", "14", "yes", "PASS"), ("removed", "6", "6", "yes", "PASS")])

    def test_unplaced_cram_records_are_read_without_the_index(self):
        env = dict(os.environ, FAKE_SAMTOOLS_CRAM_STAR_LAST="1")
        ref = os.path.join(self.d, "toy.fa")
        by_index = subprocess.run([self.samtools, "view", "--no-PG", "-T", ref, self.main[1], "*"], env=env, capture_output=True, check=True).stdout.splitlines()
        by_filter = subprocess.run([self.samtools, "view", "--no-PG", "-T", ref, "-e", 'rname=="*"', self.main[1]], env=env, capture_output=True, check=True).stdout.splitlines()
        self.assertEqual((len(by_index), len(by_filter)), (1, 2))
        out = os.path.join(self.d, "star.tsv")
        rc, err, _dt = pf.run_script("cram_compare", self.args(3, out), env={"FAKE_SAMTOOLS_CRAM_STAR_LAST": "1"})
        self.assertEqual(rc, 0, err)
        rows = [line.split("\t") for line in Path(out).read_text().splitlines()]
        self.assertEqual([(r[0], r[3], r[4], r[8]) for r in rows[1:]], [("main", "14", "14", "PASS"), ("removed", "6", "6", "PASS")])

    def test_worker_dying_at_start_stops_the_comparison(self):
        out = os.path.join(self.d, "dead.tsv")
        rc, err, dt = pf.run_script("cram_compare", self.args(3, out), mode="die_at_start")
        self.assertEqual(rc, 1, err)
        self.assertIn("STOP a worker process of the pool died before it returned its result", err)
        self.assertIn("exit codes of the 3 workers", err)
        self.assertLess(dt, 30)
        self.assertFalse(os.path.exists(out))

    def test_failed_region_stops_the_other_workers(self):
        out = os.path.join(self.d, "fail.tsv")
        rc, err, dt = pf.run_script("cram_compare", self.args(3, out), env={"FAKE_SAMTOOLS_FAIL": "chrA", "FAKE_SAMTOOLS_ENDLESS": "chrB"})
        self.assertEqual(rc, 1, err)
        self.assertIn("STOP samtools exited 3", err)
        self.assertLess(dt, 30)
        self.assertFalse(os.path.exists(out))


if __name__ == "__main__":
    unittest.main()
