"""Unit tests for bin/build_reference.py on a small genome and the committed spike-ins."""

import gzip
import hashlib
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "src", "bin"))

import build_reference as br

SPIKEINS = os.path.join(ROOT, "references", "spikeins")
GENOME = (
    (">1 dna:chromosome chromosome:TOY:1:1:130:1 REF", "ACGT" * 30 + "acgtacgtac"),
    (">MT dna:chromosome chromosome:TOY:MT:1:64:1 REF", "CG" * 32),
    (">JH1.1 dna:scaffold scaffold:TOY:JH1.1:1:20:1 REF", "ACGTNNNNNNNNNNACGTAC"),
)


def write_genome(path, records=GENOME, compress=True):
    opener = gzip.open if compress else open
    with opener(path, "wt") as fh:
        for header, seq in records:
            fh.write(header + "\n")
            for i in range(0, len(seq), 50):
                fh.write(seq[i:i + 50] + "\n")


def read_rows(path):
    with open(path) as fh:
        lines = [line.rstrip("\n").split("\t") for line in fh]
    return [dict(zip(lines[0], f)) for f in lines[1:]]


class Build(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name
        self.genome = os.path.join(self.d, "toy.dna.fa.gz")
        write_genome(self.genome)

    def tearDown(self):
        self.tmp.cleanup()

    def run_build(self, extra=None, spikeins=("phage_lambda", "plasmid_puc19c")):
        args = [
            "build",
            "--genome", self.genome,
            "--spikeins", os.path.join(SPIKEINS, "spikeins.tsv"),
            "--fasta", os.path.join(self.d, "out.fa"),
            "--contigs", os.path.join(self.d, "out.contigs.tsv"),
        ]
        for name in spikeins:
            args += ["--spikein", os.path.join(SPIKEINS, name + ".fa")]
        br.main(args + (extra or []))
        return read_rows(os.path.join(self.d, "out.contigs.tsv"))

    def test_names_and_roles_from_ensembl_headers(self):
        rows = self.run_build()
        self.assertEqual([r["name"] for r in rows], ["1", "MT", "JH1.1", "phage_lambda", "plasmid_puc19c"])
        self.assertEqual([r["role"] for r in rows], ["assembled-molecule", "assembled-molecule", "unknown", "spike-in", "spike-in"])
        self.assertEqual(rows[0]["length"], "130")
        self.assertEqual(rows[0]["md5"], hashlib.md5(GENOME[0][1].upper().encode()).hexdigest())
        self.assertEqual(rows[3]["md5"], "509bdb356475a21077713babc47a4a35")
        self.assertEqual(rows[4]["accession"], "L09137.2")
        self.assertEqual(rows[0]["source_file"], "toy.dna.fa.gz")

    def test_fasta_keeps_case_and_wraps_at_60(self):
        self.run_build()
        with open(os.path.join(self.d, "out.fa")) as fh:
            lines = fh.read().splitlines()
        self.assertEqual(lines[0], ">1")
        self.assertEqual(len(lines[1]), 60)
        self.assertEqual(lines[3], "acgtacgtac")
        self.assertIn(">phage_lambda J02459.1", lines)

    def test_plain_genome(self):
        write_genome(self.genome, compress=False)
        self.assertEqual(len(self.run_build()), 5)

    def test_contigs_table_renames(self):
        table = os.path.join(self.d, "genome_contigs.tsv")
        with open(table, "w") as fh:
            fh.write("source_name\tname\trole\taccession\n")
            fh.write("1\tchr1\tassembled-molecule\tTOY0001.1\n")
            fh.write("MT\tchrM\tassembled-molecule\tTOY0002.1\n")
            fh.write("JH1.1\tchrUn_JH1v1\tunplaced-scaffold\tJH1.1\n")
        rows = self.run_build(["--genome-contigs", table])
        self.assertEqual([r["name"] for r in rows[:3]], ["chr1", "chrM", "chrUn_JH1v1"])
        self.assertEqual(rows[2]["role"], "unplaced-scaffold")
        self.assertEqual(rows[2]["source_name"], "JH1.1")
        with open(os.path.join(self.d, "out.fa")) as fh:
            self.assertEqual(fh.readline().rstrip("\n"), ">chr1 TOY0001.1")

    def test_contigs_table_checks_length_and_md5(self):
        table = os.path.join(self.d, "genome_contigs.tsv")
        good = hashlib.md5(GENOME[1][1].encode()).hexdigest()
        for md5, fails in ((good, False), ("0" * 32, True)):
            with open(table, "w") as fh:
                fh.write("source_name\tname\trole\tlength\tmd5\n")
                fh.write("1\tchr1\tassembled-molecule\t130\t\n")
                fh.write("MT\tchrM\tassembled-molecule\t64\t%s\n" % md5)
                fh.write("JH1.1\tchrUn_JH1v1\tunplaced-scaffold\t\t\n")
            if fails:
                with self.assertRaises(SystemExit):
                    self.run_build(["--genome-contigs", table])
            else:
                self.assertEqual(self.run_build(["--genome-contigs", table])[1]["md5"], good)

    def test_contigs_table_must_cover_the_genome(self):
        table = os.path.join(self.d, "genome_contigs.tsv")
        with open(table, "w") as fh:
            fh.write("source_name\tname\trole\n1\tchr1\tassembled-molecule\nMT\tchrM\tassembled-molecule\n")
        with self.assertRaises(SystemExit):
            self.run_build(["--genome-contigs", table])

    def test_contigs_table_cannot_list_absent_sequences(self):
        table = os.path.join(self.d, "genome_contigs.tsv")
        with open(table, "w") as fh:
            fh.write("source_name\tname\trole\n")
            for source in ("1", "MT", "JH1.1", "2"):
                fh.write("%s\tc%s\tassembled-molecule\n" % (source, source))
        with self.assertRaises(SystemExit):
            self.run_build(["--genome-contigs", table])

    def test_altered_spikein_stops(self):
        path = os.path.join(self.d, "plasmid_puc19c.fa")
        with open(os.path.join(SPIKEINS, "plasmid_puc19c.fa")) as src, open(path, "w") as dst:
            text = src.read()
            dst.write(text[:40] + ("A" if text[40] != "A" else "C") + text[41:])
        args = [
            "build",
            "--genome", self.genome,
            "--spikeins", os.path.join(SPIKEINS, "spikeins.tsv"),
            "--spikein", path,
            "--fasta", os.path.join(self.d, "out.fa"),
            "--contigs", os.path.join(self.d, "out.contigs.tsv"),
        ]
        with self.assertRaises(SystemExit):
            br.main(args)

    def test_name_clash_with_spikein_stops(self):
        write_genome(self.genome, GENOME + ((">phage_lambda dna:chromosome", "ACGT"),))
        with self.assertRaises(SystemExit):
            self.run_build()

    def test_repeated_genome_sequence_stops(self):
        write_genome(self.genome, GENOME + (GENOME[1],))
        with self.assertRaises(SystemExit):
            self.run_build()


class Digests(unittest.TestCase):
    def test_refget_example(self):
        self.assertEqual(br.digests("ACGT")[2], "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2")

    def test_case_does_not_change_digests(self):
        self.assertEqual(br.digests("acgt"), br.digests("ACGT"))


class Verify(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = self.tmp.name
        self.contigs = os.path.join(d, "ref.contigs.tsv")
        self.fai = os.path.join(d, "ref.fa.fai")
        self.dict = os.path.join(d, "ref.dict")
        with open(self.contigs, "w") as fh:
            fh.write("\t".join(br.COLUMNS) + "\n")
            fh.write("chr1\t130\taaa\tt1\t\tassembled-molecule\t1\tg.fa\n")
            fh.write("phage_lambda\t48502\t509bdb356475a21077713babc47a4a35\tt2\tJ02459.1\tspike-in\tphage_lambda\tphage_lambda.fa\n")
        self.write_index(("chr1", 130, "aaa"), ("phage_lambda", 48502, "509bdb356475a21077713babc47a4a35"))

    def tearDown(self):
        self.tmp.cleanup()

    def write_index(self, *rows):
        with open(self.fai, "w") as fh:
            for name, length, _m5 in rows:
                fh.write("%s\t%d\t6\t60\t61\n" % (name, length))
        with open(self.dict, "w") as fh:
            fh.write("@HD\tVN:1.0\tSO:unsorted\n")
            for name, length, m5 in rows:
                fh.write("@SQ\tSN:%s\tLN:%d\tM5:%s\tUR:file:ref.fa\n" % (name, length, m5))

    def run_verify(self):
        br.main(["verify", "--contigs", self.contigs, "--fai", self.fai, "--dict", self.dict])

    def test_matching_index_passes(self):
        self.run_verify()

    def test_md5_mismatch_stops(self):
        self.write_index(("chr1", 130, "bbb"), ("phage_lambda", 48502, "509bdb356475a21077713babc47a4a35"))
        with self.assertRaises(SystemExit):
            self.run_verify()

    def test_order_mismatch_stops(self):
        self.write_index(("phage_lambda", 48502, "509bdb356475a21077713babc47a4a35"), ("chr1", 130, "aaa"))
        with self.assertRaises(SystemExit):
            self.run_verify()


if __name__ == "__main__":
    unittest.main()
