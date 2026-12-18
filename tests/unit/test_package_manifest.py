"""Unit tests for bin/package_manifest.py: the exact file set, the manifest content and the stub mode."""

import hashlib
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import package_manifest as pm

P = "AA1.v2"


def make_package(d, aligner="bwameth", markdup="picard", keep_removed=True, fastqc=False):
    pkg = os.path.join(d, "pkg")
    os.makedirs(pkg)
    files = []
    for name in pm.expected_files(P, aligner, markdup, keep_removed, fastqc):
        path = os.path.join(pkg, name)
        with open(path, "w") as fh:
            fh.write(name + "\n")
        files.append(path)
    with open(os.path.join(pkg, P + ".cram_check.tsv"), "w") as fh:
        fh.write("label\tcram_records\tcram_canonical_sha256\tstatus\nmain\t10\tabc\tPASS\nremoved\t2\tdef\tPASS\n")
    with open(os.path.join(pkg, P + ".filter_counts.tsv"), "w") as fh:
        fh.write("metric\tvalue\nprimary_records\t12\nfragments\t6\ndropped_fragments\t1\nremoved_primary_records\t2\n")
    fp = os.path.join(d, "fp.tsv")
    with open(fp, "w") as fh:
        fh.write("context\tuncompressed_sha256\tuncompressed_lines\nCpG\taaa\t5\nCHG\tbbb\t6\nCHH\tccc\t7\n")
    ver = os.path.join(d, "versions.a.tsv")
    with open(ver, "w") as fh:
        fh.write("TRIM_GALORE\ttrim_galore\t2.3.0\nBWAMETH_ALIGN\tbwa\t0.7.19-r1273\n")
    return files, fp, ver


def args_for(d, files, fp, ver, aligner="bwameth", markdup="picard", keep_removed="true", fastqc="false", extra=()):
    return [
        "--prefix", P,
        "--aligner", aligner,
        "--markdup", markdup,
        "--keep-removed", keep_removed,
        "--fastqc", fastqc,
        "--calls-fingerprint", fp,
        "--versions", ver,
        "--out-dir", d,
        "--files",
    ] + list(files) + list(extra)


class Manifest(unittest.TestCase):
    def test_complete_package(self):
        with tempfile.TemporaryDirectory() as d:
            files, fp, ver = make_package(d)
            pm.main(args_for(d, files, fp, ver))
            rows = [line.split("\t") for line in Path(os.path.join(d, P + ".contents.tsv")).read_text().splitlines()]
            self.assertEqual(rows[0], ["name", "bytes", "sha256", "kind"])
            names = [r[0] for r in rows[1:]]
            self.assertEqual(names, sorted(names))
            self.assertIn(P + ".versions.tsv", names)
            self.assertIn(P + ".fingerprint.tsv", names)
            self.assertNotIn(P + ".contents.tsv", names)
            self.assertEqual(len(names), len(files) + 2)
            for name, size, sha, _kind in rows[1:]:
                path = os.path.join(d, "pkg", name) if os.path.exists(os.path.join(d, "pkg", name)) else os.path.join(d, name)
                data = Path(path).read_bytes()
                self.assertEqual(int(size), len(data))
                self.assertEqual(sha, hashlib.sha256(data).hexdigest())
            kinds = {r[0]: r[3] for r in rows[1:]}
            self.assertEqual(kinds[P + ".CpG.bedGraph.gz"], "calls")
            self.assertEqual(kinds[P + ".cram"], "alignments")
            self.assertEqual(kinds[P + ".removed.cram"], "removed_alignments")
            self.assertEqual(kinds[P + ".cram_check.tsv"], "check")
            self.assertNotIn("other", kinds.values())
            fpt = Path(os.path.join(d, P + ".fingerprint.tsv")).read_text()
            self.assertIn("CHH_uncompressed_sha256\tccc", fpt)
            self.assertIn("cram_main_canonical_sha256\tabc", fpt)
            self.assertIn("filter_dropped_fragments\t1", fpt)
            vt = Path(os.path.join(d, P + ".versions.tsv")).read_text()
            self.assertIn("BWAMETH_ALIGN\tbwa\t0.7.19-r1273", vt)
            self.assertIn("PACKAGE_MANIFEST\tpython\t", vt)

    def test_missing_file_stops(self):
        with tempfile.TemporaryDirectory() as d:
            files, fp, ver = make_package(d)
            with self.assertRaises(SystemExit):
                pm.main(args_for(d, [f for f in files if not f.endswith(".stats.txt")], fp, ver))

    def test_extra_file_stops(self):
        with tempfile.TemporaryDirectory() as d:
            files, fp, ver = make_package(d)
            extra = os.path.join(d, "pkg", P + ".extra.txt")
            open(extra, "w").close()
            with self.assertRaises(SystemExit):
                pm.main(args_for(d, files + [extra], fp, ver))

    def test_mode_changes_the_expected_set(self):
        with tempfile.TemporaryDirectory() as d:
            files, fp, ver = make_package(d)
            with self.assertRaises(SystemExit):
                pm.main(args_for(d, files, fp, ver, aligner="parabricks", markdup="both"))

    def test_both_mode_with_parabricks(self):
        with tempfile.TemporaryDirectory() as d:
            files, fp, ver = make_package(d, aligner="parabricks", markdup="both", keep_removed=False, fastqc=True)
            pm.main(args_for(d, files, fp, ver, aligner="parabricks", markdup="both", keep_removed="false", fastqc="true"))
            names = Path(os.path.join(d, P + ".contents.tsv")).read_text()
            self.assertIn(P + ".dup_compare.tsv", names)
            self.assertIn(P + ".pb_duplicate_metrics.txt", names)
            self.assertIn(P + ".R1_fastqc.zip", names)
            self.assertNotIn(P + ".removed.cram", names)

    def test_stub_skips_the_fingerprint(self):
        with tempfile.TemporaryDirectory() as d:
            files, _fp, ver = make_package(d)
            empty = os.path.join(d, "empty.tsv")
            open(empty, "w").close()
            pm.main(args_for(d, files, empty, ver, extra=["--stub"]))
            self.assertIn("stub\t1", Path(os.path.join(d, P + ".fingerprint.tsv")).read_text())

    def test_bad_versions_line_stops(self):
        with tempfile.TemporaryDirectory() as d:
            files, fp, ver = make_package(d)
            with open(ver, "a") as fh:
                fh.write("ONLY_TWO\tfields\n")
            with self.assertRaises(SystemExit):
                pm.main(args_for(d, files, fp, ver))


if __name__ == "__main__":
    unittest.main()
