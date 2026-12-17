"""Unit tests for bin/fragment_filter.py on synthetic SAM records built in code."""

import gzip
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "src", "bin")
sys.path.insert(0, BIN)

import emseq_sam
import fragment_filter as ff
import pool_fixtures as pf

R1_FWD = 99
R2_REV = 147
R1_REV = 83
R2_FWD = 163


def sam(qname, flag, seq, as_score=None, xs_score=None, rname="toy_decoy", pos=100):
    """Return one SAM line (bytes) with only the fields the scan reads."""
    unmapped = flag & 0x4
    fields = [
        qname,
        str(flag),
        rname,
        str(pos),
        "0" if unmapped else "60",
        "*" if unmapped else "%dM" % len(seq),
        "=",
        str(pos),
        "0",
        seq,
        "I" * len(seq),
    ]
    if as_score is not None:
        fields.append("AS:i:%d" % as_score)
    if xs_score is not None:
        fields.append("XS:i:%d" % xs_score)
    return "\t".join(fields).encode()


def neutral(n=100):
    return ("ACGT" * (n // 4 + 1))[:n]


def default_rules():
    return ff.Rules(0, "0.90", 10)


def bits_of(line, rules=None):
    state = ff.ScanState(rules or default_rules())
    state.add(line)
    return state.dropped.get(line.split(b"\t")[0], 0)


class XsRule(unittest.TestCase):
    def test_xs_above_as_drops(self):
        self.assertTrue(bits_of(sam("r1", R1_FWD, neutral(), 100, 101)) & ff.BIT_XS_R1)

    def test_xs_on_read_2_sets_the_read_2_bit(self):
        b = bits_of(sam("r1", R2_REV, neutral(), 100, 130))
        self.assertTrue(b & ff.BIT_XS_R2)
        self.assertFalse(b & ff.BIT_XS_R1)

    def test_tie_keeps(self):
        self.assertEqual(bits_of(sam("r1", R1_FWD, neutral(), 100, 100)), 0)

    def test_xs_below_as_keeps(self):
        self.assertEqual(bits_of(sam("r1", R1_FWD, neutral(), 100, 99)), 0)

    def test_no_xs_keeps(self):
        self.assertEqual(bits_of(sam("r1", R1_FWD, neutral(), 100, None)), 0)

    def test_no_as_keeps(self):
        self.assertEqual(bits_of(sam("r1", R1_FWD, neutral(), None, 120)), 0)

    def test_unmapped_record_cannot_trigger(self):
        self.assertEqual(bits_of(sam("r1", 0x1 | 0x4 | 0x40, neutral(), 0, 50)), 0)

    def test_threshold_from_argument(self):
        rules = ff.Rules(5, "0.90", 10)
        self.assertEqual(bits_of(sam("r1", R1_FWD, neutral(), 100, 105), rules), 0)
        self.assertTrue(bits_of(sam("r1", R1_FWD, neutral(), 100, 106), rules) & ff.BIT_XS_R1)


class DarkRule(unittest.TestCase):
    def test_forward_r2_with_90_percent_g_drops(self):
        seq = "A" * 10 + "G" * 90
        b = bits_of(sam("r", R2_FWD, seq, 50, 0))
        self.assertTrue(b & ff.BIT_DARK_FRACTION)
        self.assertFalse(b & ff.BIT_DARK_RUN)

    def test_forward_r2_with_89_percent_g_keeps(self):
        seq = "A" * 11 + "G" * 89
        self.assertEqual(bits_of(sam("r", R2_FWD, seq, 50, 0)), 0)

    def test_exact_fraction_has_no_rounding_error(self):
        seq = "A" + "G" * 9
        self.assertTrue(bits_of(sam("r", R2_FWD, seq, 10, 0)) & ff.BIT_DARK_FRACTION)

    def test_reverse_r2_with_90_percent_c_in_seq_drops(self):
        seq = "C" * 90 + "A" * 10
        b = bits_of(sam("r", R2_REV, seq, 50, 0))
        self.assertTrue(b & ff.BIT_DARK_FRACTION)
        self.assertFalse(b & ff.BIT_DARK_RUN)

    def test_reverse_r2_with_90_percent_g_in_seq_keeps(self):
        seq = "G" * 90 + "A" * 10
        self.assertEqual(bits_of(sam("r", R2_REV, seq, 50, 0)), 0)

    def test_forward_r2_starting_with_10_g_drops(self):
        seq = "G" * 10 + neutral(90).replace("G", "A")
        b = bits_of(sam("r", R2_FWD, seq, 90, 0))
        self.assertTrue(b & ff.BIT_DARK_RUN)
        self.assertFalse(b & ff.BIT_DARK_FRACTION)

    def test_forward_r2_starting_with_9_g_keeps(self):
        seq = "G" * 9 + "A" + neutral(90).replace("G", "A")
        self.assertEqual(bits_of(sam("r", R2_FWD, seq, 90, 0)), 0)

    def test_reverse_r2_ending_with_10_c_drops(self):
        seq = neutral(90).replace("C", "A") + "C" * 10
        self.assertTrue(bits_of(sam("r", R2_REV, seq, 90, 0)) & ff.BIT_DARK_RUN)

    def test_reverse_r2_starting_with_10_c_in_seq_keeps(self):
        seq = "C" * 10 + neutral(90).replace("C", "A")
        self.assertEqual(bits_of(sam("r", R2_REV, seq, 90, 0)), 0)

    def test_g_rich_r1_keeps(self):
        self.assertEqual(bits_of(sam("r", R1_FWD, "G" * 100, 100, 0)), 0)
        self.assertEqual(bits_of(sam("r", R1_REV, "C" * 100, 100, 0)), 0)

    def test_unmapped_dark_r2_is_marked(self):
        b = bits_of(sam("r", 1 | 4 | 128 | 32, "G" * 100, 0, 0))
        self.assertTrue(b & ff.BIT_DARK_FRACTION)
        self.assertTrue(b & ff.BIT_R2_UNMAPPED)

    def test_unmapped_r2_with_reverse_flag_and_unflipped_seq_drops(self):
        b = bits_of(sam("r", 1 | 4 | 16 | 32 | 128, "G" * 100, 0, 0))
        self.assertTrue(b & ff.BIT_DARK_FRACTION)
        self.assertTrue(b & ff.BIT_DARK_RUN)
        self.assertTrue(b & ff.BIT_R2_UNMAPPED)

    def test_unmapped_r2_with_reverse_flag_and_flipped_seq_drops(self):
        b = bits_of(sam("r", 1 | 4 | 16 | 32 | 128, "A" * 5 + "C" * 95, 0, 0))
        self.assertTrue(b & ff.BIT_DARK_FRACTION)
        self.assertTrue(b & ff.BIT_DARK_RUN)

    def test_unmapped_r2_run_in_either_orientation(self):
        self.assertTrue(bits_of(sam("r", 1 | 4 | 128, "G" * 10 + "A" * 90, 0, 0)) & ff.BIT_DARK_RUN)
        self.assertTrue(bits_of(sam("r", 1 | 4 | 128, "A" * 90 + "C" * 10, 0, 0)) & ff.BIT_DARK_RUN)
        self.assertEqual(bits_of(sam("r", 1 | 4 | 128, "C" * 9 + "A" * 82 + "G" * 9, 0, 0)), 0)

    def test_mapped_reverse_r2_is_tested_in_one_orientation_only(self):
        self.assertEqual(bits_of(sam("r", R2_REV, "G" * 100, 100, 0)), 0)

    def test_thresholds_from_arguments(self):
        rules = ff.Rules(0, "0.80", 12)
        self.assertTrue(bits_of(sam("r", R2_FWD, "A" * 20 + "G" * 80, 50, 0), rules) & ff.BIT_DARK_FRACTION)
        self.assertEqual(bits_of(sam("r", R2_FWD, "G" * 11 + "A" * 89, 50, 0), rules), 0)
        self.assertTrue(bits_of(sam("r", R2_FWD, "G" * 12 + "A" * 88, 50, 0), rules) & ff.BIT_DARK_RUN)

    def test_g_profile(self):
        self.assertEqual(ff.g_profile(0, b"GGGAG"), (4, 3))
        self.assertEqual(ff.g_profile(0x10, b"ACCC"), (3, 3))


class Fragments(unittest.TestCase):
    def test_trigger_on_r1_drops_the_whole_fragment_once(self):
        state = ff.scan_stream(
            [sam("f1", R1_FWD, neutral(), 100, 120), sam("f1", R2_REV, neutral(), 100, 0), sam("f2", R1_FWD, neutral(), 100, 0), sam("f2", R2_REV, neutral(), 100, 0)],
            default_rules(),
        )
        self.assertEqual(list(state.dropped), [b"f1"])

    def test_both_mates_triggering_give_one_name(self):
        state = ff.scan_stream([sam("f1", R1_FWD, neutral(), 100, 120), sam("f1", R2_FWD, "G" * 100, 100, 0)], default_rules())
        self.assertEqual(list(state.dropped), [b"f1"])
        b = state.dropped[b"f1"]
        self.assertTrue(b & ff.BIT_XS_R1 and b & ff.BIT_DARK_FRACTION and b & ff.BIT_PROPER)

    def test_refuses_secondary_supplementary_and_missing_seq(self):
        for line in (
            sam("s", R1_FWD | 0x100, neutral(), 100, 0),
            sam("s", R1_FWD | 0x800, neutral(), 100, 0),
            sam("s", R1_FWD, "*", 100, 0),
        ):
            with self.assertRaises(emseq_sam.PipelineCheckError):
                ff.scan_stream([line], default_rules())

    def test_refuses_unpaired_records(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            ff.scan_stream([sam("u", 0, neutral(), 100, 0)], default_rules())

    def test_counts(self):
        lines = [
            sam("a", R1_FWD, neutral(), 100, 120),
            sam("a", R2_REV, neutral(), 100, 0),
            sam("b", R1_FWD, neutral(), 100, 0),
            sam("b", R2_FWD, "G" * 100, 100, 0),
            sam("c", R1_FWD & ~0x2, neutral(), 100, 130),
            sam("c", R2_FWD & ~0x2, "G" * 12 + "A" * 88, 100, 0),
            sam("d", R1_FWD, neutral(), 100, 0),
            sam("d", R2_REV, neutral(), 100, 0),
        ]
        rows = dict(ff.summarise(ff.scan_stream(lines, default_rules()), True))
        self.assertEqual(rows["primary_records"], 8)
        self.assertEqual(rows["fragments"], 4)
        self.assertEqual(rows["dropped_fragments"], 3)
        self.assertEqual(rows["dropped_xs_only"], 1)
        self.assertEqual(rows["dropped_dark_only"], 1)
        self.assertEqual(rows["dropped_both"], 1)
        self.assertEqual(rows["dark_by_fraction"], 1)
        self.assertEqual(rows["dark_by_leading_run"], 2)
        self.assertEqual(rows["xs_on_r1"], 2)
        self.assertEqual(rows["xs_on_r2"], 0)
        self.assertEqual(rows["dropped_proper_pair"], 2)
        self.assertEqual(rows["dropped_not_proper_pair"], 1)

    def test_mapped_records_without_tags_are_counted(self):
        lines = [
            sam("a", R1_FWD, neutral(), 100, 0) + b"\tYD:Z:f",
            sam("a", R2_REV, neutral(), None, 0),
            sam("b", R1_FWD, neutral(), 100, None),
            sam("b", 0x1 | 0x4 | 0x80, neutral()),
        ]
        rows = dict(ff.summarise(ff.scan_stream(lines, default_rules()), True))
        self.assertEqual(rows["mapped_primary"], 3)
        self.assertEqual(rows["mapped_primary_missing_as"], 1)
        self.assertEqual(rows["mapped_primary_missing_xs"], 1)
        self.assertEqual(rows["mapped_primary_missing_yd"], 2)
        self.assertEqual(rows["dropped_fragments"], 0)

    def test_tag_counts_merge(self):
        a = ff.scan_stream([sam("a", R1_FWD, neutral(), 100, None), sam("a", R2_REV, neutral(), 100, 0)], default_rules())
        b = ff.scan_stream([sam("b", R1_FWD, neutral(), None, 0), sam("b", R2_REV, neutral(), 100, 0)], default_rules())
        a.merge(b)
        rows = dict(ff.summarise(a, True))
        self.assertEqual((rows["mapped_primary"], rows["mapped_primary_missing_as"], rows["mapped_primary_missing_xs"]), (4, 1, 1))

    def test_unequal_read_counts_fail(self):
        state = ff.scan_stream([sam("a", R1_FWD, neutral(), 100, 0)], default_rules())
        with self.assertRaises(emseq_sam.PipelineCheckError):
            ff.summarise(state, True)

    def test_disabled_filter_writes_an_empty_drop_list(self):
        state = ff.scan_stream([sam("a", R1_FWD, neutral(), 100, 120), sam("a", R2_REV, neutral(), 100, 0)], default_rules())
        with tempfile.TemporaryDirectory() as d:
            drop = os.path.join(d, "drop.txt")
            counts = os.path.join(d, "counts.tsv")
            reasons = os.path.join(d, "reasons.tsv.gz")
            rows = dict(ff.write_scan_outputs(state, default_rules(), False, drop, counts, reasons, "AA1"))
            self.assertEqual(Path(drop).read_bytes(), b"")
            self.assertEqual(rows["candidate_fragments"], 1)
            self.assertEqual(rows["dropped_fragments"], 0)
            with gzip.open(reasons, "rt") as fh:
                self.assertEqual(len(fh.read().splitlines()), 2)

    def test_reasons_file_is_reproducible(self):
        state = ff.scan_stream([sam("a", R1_FWD, neutral(), 100, 120), sam("a", R2_REV, neutral(), 100, 0)], default_rules())
        with tempfile.TemporaryDirectory() as d:
            outs = []
            for k in (1, 2):
                r = os.path.join(d, "r%d.gz" % k)
                ff.write_scan_outputs(state, default_rules(), True, os.path.join(d, "d%d" % k), os.path.join(d, "c%d" % k), r, "AA1")
                outs.append(Path(r).read_bytes())
            self.assertEqual(outs[0], outs[1])

    def test_rules_reject_bad_thresholds(self):
        with self.assertRaises(emseq_sam.PipelineCheckError):
            ff.Rules(0, "0", 10)
        with self.assertRaises(emseq_sam.PipelineCheckError):
            ff.Rules(0, "1.5", 10)
        with self.assertRaises(emseq_sam.PipelineCheckError):
            ff.Rules(0, "0.9", 0)


class Verify(unittest.TestCase):
    def scan_counts(self, dropped, enabled=1):
        return {"dropped_fragments": str(dropped), "filter_enabled": str(enabled)}

    def test_consistent_counts_pass(self):
        checks = ff.verify(self.scan_counts(3), {"records_processed": 100, "records_filter_accepted": 93, "records_filter_rejected": 7}, [("chr1", 10, 90, 2), ("*", 0, 0, 8)], 6)
        self.assertTrue(all(c[3] == "PASS" for c in checks))

    def test_removed_primary_mismatch_fails(self):
        checks = ff.verify(self.scan_counts(3), {"records_processed": 100, "records_filter_accepted": 93, "records_filter_rejected": 7}, [("chr1", 10, 92, 8)], 5)
        self.assertEqual([c[0] for c in checks if c[3] == "FAIL"], ["removed_primary_equals_twice_dropped"])

    def test_processed_mismatch_fails(self):
        checks = ff.verify(self.scan_counts(3), {"records_processed": 99, "records_filter_accepted": 92, "records_filter_rejected": 7}, [("chr1", 10, 92, 8)], 6)
        self.assertEqual([c[0] for c in checks if c[3] == "FAIL"], ["pass2_processed_equals_idxstats_total"])

    def test_accepted_plus_rejected_mismatch_fails(self):
        checks = ff.verify(self.scan_counts(3), {"records_processed": 100, "records_filter_accepted": 90, "records_filter_rejected": 7}, [("chr1", 10, 92, 8)], 6)
        self.assertEqual([c[0] for c in checks if c[3] == "FAIL"], ["pass2_accepted_plus_rejected"])

    def test_disabled_filter_must_reject_nothing(self):
        checks = ff.verify(self.scan_counts(0, 0), {"records_processed": 100, "records_filter_accepted": 99, "records_filter_rejected": 1}, [("chr1", 10, 92, 8)], 0)
        self.assertIn("disabled_filter_rejects_nothing", [c[0] for c in checks if c[3] == "FAIL"])

    def test_verify_command_exits_non_zero_on_mismatch(self):
        with tempfile.TemporaryDirectory() as d:
            scan = os.path.join(d, "scan.tsv")
            with open(scan, "w") as fh:
                fh.write("metric\tvalue\nfilter_enabled\t1\ndropped_fragments\t2\nprimary_records\t10\n")
            pass2 = os.path.join(d, "p.json")
            with open(pass2, "w") as fh:
                json.dump({"records_processed": 10, "records_filter_accepted": 6, "records_filter_rejected": 4}, fh)
            idx = os.path.join(d, "idx.tsv")
            with open(idx, "w") as fh:
                fh.write("chr1\t100\t10\t0\n*\t0\t0\t0\n")
            out = os.path.join(d, "out.tsv")
            ff.main(["verify", "--scan", scan, "--pass2", pass2, "--idxstats", idx, "--removed-primary", "4", "--out", out])
            self.assertIn("check_removed_primary_equals_twice_dropped\tPASS", Path(out).read_text())
            with self.assertRaises(SystemExit) as cm:
                ff.main(["verify", "--scan", scan, "--pass2", pass2, "--idxstats", idx, "--removed-primary", "3", "--out", out])
            self.assertNotEqual(cm.exception.code, 0)


class ScanCommand(unittest.TestCase):
    def test_scan_reads_standard_input(self):
        lines = b"\n".join([sam("a", R1_FWD, neutral(), 100, 120), sam("a", R2_REV, neutral(), 100, 0), sam("b", R1_FWD, neutral(), 100, 0), sam("b", R2_REV, neutral(), 100, 0)]) + b"\n"
        with tempfile.TemporaryDirectory() as d:
            args = [
                sys.executable,
                *pf.SHOW_RESOURCE_WARNINGS,
                os.path.join(BIN, "fragment_filter.py"),
                "scan",
                "--sample",
                "AA1",
                "--xs-over-as",
                "0",
                "--dark-min-g-fraction",
                "0.90",
                "--dark-min-leading-g",
                "10",
                "--enabled",
                "--drop-out",
                os.path.join(d, "drop.txt"),
                "--counts-out",
                os.path.join(d, "counts.tsv"),
                "--reasons-out",
                os.path.join(d, "reasons.tsv.gz"),
            ]
            res = subprocess.run(args, input=lines, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            pf.pass_on_resource_warnings(res.stderr)
            self.assertEqual(res.returncode, 0, res.stderr.decode())
            self.assertEqual(Path(os.path.join(d, "drop.txt")).read_bytes(), b"a\n")
            counts = emseq_sam.read_tsv_pairs(os.path.join(d, "counts.tsv"))
            self.assertEqual(counts["dropped_fragments"], "1")
            self.assertEqual(counts["xs_over_as"], "0")
            self.assertEqual(counts["dark_min_g_fraction"], "0.90")
            self.assertEqual(counts["mapped_primary"], "4")
            self.assertEqual(counts["mapped_primary_missing_xs"], "0")
            self.assertEqual(counts["mapped_primary_missing_yd"], "4")

    def test_scan_stops_on_secondary_input(self):
        line = sam("a", R1_FWD | 0x100, neutral(), 100, 120) + b"\n"
        with tempfile.TemporaryDirectory() as d:
            args = [
                sys.executable,
                *pf.SHOW_RESOURCE_WARNINGS,
                os.path.join(BIN, "fragment_filter.py"),
                "scan",
                "--sample",
                "AA1",
                "--xs-over-as",
                "0",
                "--dark-min-g-fraction",
                "0.90",
                "--dark-min-leading-g",
                "10",
                "--enabled",
                "--drop-out",
                os.path.join(d, "drop.txt"),
                "--counts-out",
                os.path.join(d, "counts.tsv"),
                "--reasons-out",
                os.path.join(d, "reasons.tsv.gz"),
            ]
            res = subprocess.run(args, input=line, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            pf.pass_on_resource_warnings(res.stderr)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn(b"STOP", res.stderr)


CONTIGS = [("chrA", 1000), ("chrB", 1000), ("chrC", 1000)]


def scan_input(path):
    recs = []
    for name, _length in CONTIGS:
        for k in range(6):
            q = "%s_f%d" % (name, k)
            pos = 100 + 10 * k
            xs = 120 if k == 1 else 0
            if k == 3:
                recs.append(pf.record(q, R1_REV, name, pos, neutral(), ["AS:i:100", "XS:i:0", "YD:Z:r"]))
                recs.append(pf.record(q, R2_FWD, name, pos + 50, "G" * 100, ["AS:i:100", "XS:i:0", "YD:Z:f"]))
                continue
            recs.append(pf.record(q, R1_FWD, name, pos, neutral(), ["AS:i:100", "XS:i:%d" % xs, "YD:Z:f"]))
            if k == 4:
                recs.append(pf.record(q, R1_FWD | 0x100, name, pos + 5, neutral(), ["AS:i:90", "XS:i:0"]))
            recs.append(pf.record(q, R2_REV, name, pos + 50, neutral(), ["AS:i:100", "XS:i:0", "YD:Z:f"]))
    recs.append(pf.record("u0", 77, "*", 0, neutral(), rnext="*", pnext=0))
    recs.append(pf.record("u0", 141, "*", 0, "G" * 100, rnext="*", pnext=0))
    recs.append(pf.record("u1", 77, "*", 0, neutral(), rnext="*", pnext=0))
    recs.append(pf.record("u1", 141, "*", 0, neutral(), rnext="*", pnext=0))
    pf.write_sam(path, CONTIGS, recs)


class ParallelScan(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.bam = os.path.join(self.d, "aligned.sam")
        scan_input(self.bam)
        self.samtools = pf.fake_samtools_path(self.d)

    def tearDown(self):
        self.tmp.cleanup()

    def outputs(self, tag):
        return [os.path.join(self.d, tag + s) for s in (".drop.txt", ".counts.tsv", ".reasons.tsv.gz")]

    def args(self, threads, tag):
        drop, counts, reasons = self.outputs(tag)
        return ["scan", "--bam", self.bam, "--threads", threads, "--samtools", self.samtools, "--sample", "AA1", "--xs-over-as", "0",
                "--dark-min-g-fraction", "0.90", "--dark-min-leading-g", "10", "--enabled",
                "--drop-out", drop, "--counts-out", counts, "--reasons-out", reasons]

    def test_parallel_and_single_worker_write_identical_files(self):
        got = {}
        for threads in (1, 3):
            tag = "t%d" % threads
            rc, err, _dt = pf.run_script("fragment_filter", self.args(threads, tag), env={"FAKE_SAMTOOLS_DELAY": "chrA:0.8"})
            self.assertEqual(rc, 0, err)
            self.assertNotIn("Warning", err)
            self.assertEqual(pf.fork_threads(err), ["1"] * threads, err)
            self.assertEqual(pf.fork_main(err), ["1"] * threads, err)
            got[threads] = [Path(p).read_bytes() for p in self.outputs(tag)]
        self.assertEqual(got[1], got[3])
        self.assertEqual(got[3][0], b"chrA_f1\nchrA_f3\nchrB_f1\nchrB_f3\nchrC_f1\nchrC_f3\nu0\n")
        counts = emseq_sam.read_tsv_pairs(self.outputs("t3")[1])
        self.assertEqual((counts["primary_records"], counts["r1_records"], counts["dropped_fragments"]), ("40", "20", "7"))

    def test_worker_dying_at_start_stops_the_scan(self):
        rc, err, dt = pf.run_script("fragment_filter", self.args(3, "dead"), mode="die_at_start")
        self.assertEqual(rc, 1, err)
        self.assertIn("STOP a worker process of the pool died before it returned its result", err)
        self.assertIn("exit codes of the 3 workers", err)
        self.assertLess(dt, 30)
        self.assertFalse(any(os.path.exists(p) for p in self.outputs("dead")))

    def test_failed_region_stops_the_other_workers(self):
        env = {"FAKE_SAMTOOLS_FAIL": "chrA", "FAKE_SAMTOOLS_ENDLESS": "chrB"}
        rc, err, dt = pf.run_script("fragment_filter", self.args(3, "fail"), env=env)
        self.assertEqual(rc, 1, err)
        self.assertIn("STOP samtools exited 3", err)
        self.assertLess(dt, 30)
        self.assertFalse(any(os.path.exists(p) for p in self.outputs("fail")))


if __name__ == "__main__":
    unittest.main()
