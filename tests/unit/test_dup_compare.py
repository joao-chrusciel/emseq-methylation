"""Unit tests for bin/dup_compare.py on synthetic record streams."""

import gc
import os
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import dup_compare as dc
import emseq_sam
import pool_fixtures as pf


def line(name, flag, pos=100, rname=b"toy_decoy", mapq=b"60", cigar=b"10M"):
    return b"\t".join([name, str(flag).encode(), rname, str(pos).encode(), mapq, cigar, b"=", b"1", b"0", b"A", b"I"])


class Tally(unittest.TestCase):
    def test_two_by_two(self):
        a = [line(b"a", 99 | 0x400), line(b"b", 99 | 0x400), line(b"c", 99), line(b"d", 99), line(b"e", 0x1 | 0x4 | 0x40 | 0x400)]
        b = [line(b"a", 99 | 0x400), line(b"b", 99), line(b"c", 99 | 0x400), line(b"d", 99), line(b"e", 0x1 | 0x4 | 0x40)]
        n, counts = dc.tally(a, b)
        self.assertEqual(n, 5)
        self.assertEqual((counts["both"], counts["pb_only"], counts["picard_only"], counts["neither"]), (1, 2, 1, 1))
        self.assertEqual((counts["m_both"], counts["m_pb_only"], counts["m_picard_only"], counts["m_neither"]), (1, 1, 1, 1))
        self.assertEqual((counts["u_both"], counts["u_pb_only"], counts["u_picard_only"], counts["u_neither"]), (1, 1, 1, 1))
        rows = dict(dc.metrics(n, counts))
        self.assertEqual(rows["agreement_all_primary"], "0.400000")
        self.assertEqual(rows["agreement_mapped_primary"], "0.500000")
        self.assertEqual(rows["agreement_used_primary"], "0.500000")
        self.assertEqual(rows["jaccard_flagged_by_either"], "0.250000")

    def test_used_subset_follows_methyldackel_defaults(self):
        a = [line(b"a", 99, mapq=b"5"), line(b"b", 97), line(b"c", 99 | 0x200), line(b"d", 99 | 0x8), line(b"e", 99, mapq=b"10")]
        n, counts = dc.tally(a, list(a), min_mapq=10)
        self.assertEqual(n, 5)
        self.assertEqual(counts["u_neither"], 1)
        self.assertEqual(dict(dc.metrics(n, counts, 10))["used_primary_records"], 1)

    def test_five_prime_end(self):
        self.assertEqual(dc.five_prime(99, 100, b"5S10M"), 95)
        self.assertEqual(dc.five_prime(147, 100, b"10M5S"), 114)
        self.assertEqual(dc.five_prime(147, 100, b"3S4M2D4M2S"), 111)
        self.assertEqual(dc.five_prime(99, 100, b"10M"), 100)

    def test_removed_representative(self):
        reps = dc.representatives([line(b"r", 99), line(b"s", 99 | 0x400, pos=300), line(b"t", 0x1 | 0x4 | 0x80)])
        self.assertEqual(len(reps), 1)
        a = [line(b"a", 99 | 0x400), line(b"b", 99 | 0x400, pos=300)]
        b = [line(b"a", 99), line(b"b", 99, pos=300)]
        n, counts = dc.tally(a, b, removed_representatives=reps)
        self.assertEqual(counts["pb_only"], 2)
        self.assertEqual(counts["pb_only_with_removed_representative"], 1)
        rows = dict(dc.metrics(n, counts))
        self.assertEqual(rows["pb_only_with_removed_representative_approx"], 1)
        self.assertEqual(rows["pb_only_with_removed_representative_share_of_pb_only"], "0.500000")

    def test_different_names_fail(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            dc.tally([line(b"a", 99)], [line(b"b", 99)])

    def test_different_positions_fail(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            dc.tally([line(b"a", 99, 100)], [line(b"a", 99, 101)])

    def test_different_read_numbers_fail(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            dc.tally([line(b"a", 99)], [line(b"a", 147)])

    def test_different_lengths_fail(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            dc.tally([line(b"a", 99), line(b"b", 99)], [line(b"a", 99)])

    def test_empty(self):
        n, counts = dc.tally([], [])
        self.assertEqual(n, 0)
        self.assertEqual(dict(dc.metrics(n, counts))["agreement_all_primary"], "NA")


CONTIGS = [("chrA", 1000), ("chrB", 1000), ("chrC", 1000)]
FRAGMENTS = (
    ("d1", "chrA", 100, False, False, True),
    ("k1", "chrA", 100, True, False, False),
    ("k2", "chrA", 200, True, True, False),
    ("k3", "chrA", 300, False, False, False),
    ("k4", "chrA", 400, False, True, False),
    ("k5", "chrB", 100, True, True, False),
    ("k6", "chrB", 200, False, False, False),
    ("d2", "chrC", 100, True, False, True),
    ("k7", "chrC", 150, False, False, False),
)


def dup_inputs(folder):
    aligned = []
    markdup = []
    for name, contig, pos, pb, picard, dropped in FRAGMENTS:
        reads = [(99, pos, pos + 50), (147, pos + 50, pos)]
        if name == "k3":
            reads.insert(1, (355, pos + 5, pos + 50))
        for flag, p, pnext in reads:
            tags = ["NM:i:0", "RG:Z:AA1"]
            aligned.append(pf.record(name, flag | (0x400 if pb else 0), contig, p, "ACGTACGTAC", tags, pnext=pnext))
            if not dropped:
                markdup.append(pf.record(name, flag | (0x400 if picard else 0), contig, p, "ACGTACGTAC", tags, pnext=pnext))
    for flag in (77, 141):
        r = pf.record("k8", flag, "*", 0, "ACGTACGTAC", ["RG:Z:AA1"], rnext="*", pnext=0)
        aligned.append(r)
        markdup.append(r)
    paths = [os.path.join(folder, n) for n in ("aligned.sam", "markdup.sam", "drop.txt")]
    pf.write_sam(paths[0], CONTIGS, aligned)
    pf.write_sam(paths[1], CONTIGS, markdup)
    with open(paths[2], "w") as fh:
        fh.write("d1\nd2\n")
    return paths


class ParallelTally(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.aligned, self.markdup, self.drop = dup_inputs(self.d)
        self.samtools = pf.fake_samtools_path(self.d)

    def tearDown(self):
        self.tmp.cleanup()

    def args(self, threads, out):
        return ["--aligned", self.aligned, "--drop", self.drop, "--markdup", self.markdup, "--min-mapq", "10",
                "--threads", threads, "--samtools", self.samtools, "--out", out]

    def test_parallel_and_single_worker_write_identical_files(self):
        got = {}
        for threads in (1, 3):
            out = os.path.join(self.d, "t%d.tsv" % threads)
            rc, err, _dt = pf.run_script("dup_compare", self.args(threads, out), env={"FAKE_SAMTOOLS_DELAY": "chrA:0.8"})
            self.assertEqual(rc, 0, err)
            self.assertNotIn("Warning", err)
            self.assertEqual(pf.fork_threads(err), ["1"] * threads, err)
            self.assertEqual(pf.fork_main(err), ["1"] * threads, err)
            got[threads] = Path(out).read_bytes()
        self.assertEqual(got[1], got[3])
        rows = emseq_sam.read_tsv_pairs(os.path.join(self.d, "t3.tsv"))
        self.assertEqual([rows[k] for k in ("primary_records", "both", "pb_only", "picard_only", "neither")], ["16", "4", "2", "2", "8"])
        self.assertEqual(rows["pb_only_with_removed_representative_approx"], "2")

    def test_worker_dying_at_start_stops_the_tally(self):
        out = os.path.join(self.d, "dead.tsv")
        rc, err, dt = pf.run_script("dup_compare", self.args(3, out), mode="die_at_start")
        self.assertEqual(rc, 1, err)
        self.assertIn("STOP a worker process of the pool died before it returned its result", err)
        self.assertIn("exit codes of the 3 workers", err)
        self.assertLess(dt, 30)
        self.assertFalse(os.path.exists(out))

    def test_tally_error_closes_both_views(self):
        bad = os.path.join(self.d, "markdup_bad.sam")
        Path(bad).write_bytes(Path(self.markdup).read_bytes().replace(b"\nk5\t", b"\nkX\t"))
        for threads in (1, 3):
            out = os.path.join(self.d, "bad%d.tsv" % threads)
            args = self.args(threads, out)
            args[args.index(self.markdup)] = bad
            rc, err, _dt = pf.run_script("dup_compare", args)
            self.assertEqual(rc, 1, err)
            self.assertIn("STOP", err)
            self.assertIn("chrB", err)
            self.assertNotIn("ResourceWarning", err)
            self.assertFalse(os.path.exists(out))

    def test_tally_error_leaves_no_open_view(self):
        bad = os.path.join(self.d, "markdup_bad_inproc.sam")
        Path(bad).write_bytes(Path(self.markdup).read_bytes().replace(b"\nk5\t", b"\nkX\t"))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ResourceWarning)
            with self.assertRaises(emseq_sam.PipelineCheckError):
                dc._tally_region((self.samtools, self.aligned, self.drop, bad, "chrB", 10))
            gc.collect()
        self.assertEqual([str(w.message) for w in caught if issubclass(w.category, ResourceWarning)], [])

    def test_failed_region_stops_the_other_workers(self):
        out = os.path.join(self.d, "fail.tsv")
        rc, err, dt = pf.run_script("dup_compare", self.args(3, out), env={"FAKE_SAMTOOLS_FAIL": "chrA", "FAKE_SAMTOOLS_ENDLESS": "chrB"})
        self.assertEqual(rc, 1, err)
        self.assertIn("STOP samtools exited 3", err)
        self.assertLess(dt, 30)
        self.assertFalse(os.path.exists(out))


if __name__ == "__main__":
    unittest.main()
