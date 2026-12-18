"""Unit tests for bin/spikein_qc.py on synthetic bedGraphs."""

import gzip
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import emseq_sam
import spikein_qc as sq


def write_bedgraph(path, rows, context):
    with gzip.open(path, "wt") as fh:
        fh.write('track type="bedGraph" description="AA1 %s methylation levels"\n' % context)
        for contig, start, m, u in rows:
            pct = int(round(100 * m / (m + u))) if m + u else 0
            fh.write("%s\t%d\t%d\t%d\t%d\t%d\n" % (contig, start, start + 1, pct, m, u))


class SpikeIn(unittest.TestCase):
    def test_metrics(self):
        with tempfile.TemporaryDirectory() as d:
            cpg = os.path.join(d, "cpg.gz")
            chg = os.path.join(d, "chg.gz")
            chh = os.path.join(d, "chh.gz")
            write_bedgraph(cpg, [("phage_lambda", 10, 1, 99), ("phage_lambda", 20, 0, 100), ("plasmid_puc19c", 5, 95, 5), ("toy_decoy", 7, 3, 1)], "CpG")
            write_bedgraph(chg, [("phage_lambda", 11, 0, 50), ("plasmid_puc19c", 6, 1, 99)], "CHG")
            write_bedgraph(chh, [("phage_lambda", 12, 2, 198)], "CHH")
            idx = os.path.join(d, "idx.tsv")
            with open(idx, "w") as fh:
                fh.write("phage_lambda\t48502\t600\t0\nplasmid_puc19c\t2686\t100\t0\ntoy_decoy\t20000\t300\t0\n*\t0\t0\t10\n")
            out_s = os.path.join(d, "s.tsv")
            out_c = os.path.join(d, "c.tsv")
            sq.main(["--cpg", cpg, "--chg", chg, "--chh", chh, "--idxstats", idx, "--sample", "AA1", "--out-spikein", out_s, "--out-contigs", out_c])
            s = emseq_sam.read_tsv_pairs(out_s)
            self.assertEqual(s["lambda_CpG_calls"], "200")
            self.assertEqual(s["lambda_CpG_conversion"], "0.995000")
            self.assertEqual(s["lambda_CHG_conversion"], "1.000000")
            self.assertEqual(s["lambda_CHH_conversion"], "0.990000")
            self.assertEqual(s["puc19_CpG_methylation"], "0.950000")
            self.assertEqual(s["puc19_CH_conversion"], "0.990000")
            self.assertEqual(s["mapped_records_total"], "1000")
            self.assertEqual(s["lambda_mapped_share"], "0.60000000")
            rows = Path(out_c).read_text().splitlines()
            self.assertEqual(rows[0], "contig\tcontext\tlines\tmethylated\tunmethylated\tcalls")
            self.assertIn("phage_lambda\tCpG\t2\t1\t199\t200", rows)
            self.assertIn("toy_decoy\tCpG\t1\t3\t1\t4", rows)

    def test_missing_spike_in_gives_na(self):
        with tempfile.TemporaryDirectory() as d:
            paths = []
            for ctx in ("CpG", "CHG", "CHH"):
                p = os.path.join(d, ctx + ".gz")
                write_bedgraph(p, [("toy_decoy", 1, 1, 1)], ctx)
                paths.append(p)
            idx = os.path.join(d, "idx.tsv")
            with open(idx, "w") as fh:
                fh.write("toy_decoy\t100\t10\t0\n")
            out_s = os.path.join(d, "s.tsv")
            sq.main(["--cpg", paths[0], "--chg", paths[1], "--chh", paths[2], "--idxstats", idx, "--sample", "AA1", "--out-spikein", out_s, "--out-contigs", os.path.join(d, "c.tsv")])
            s = emseq_sam.read_tsv_pairs(out_s)
            self.assertEqual(s["lambda_CpG_conversion"], "NA")
            self.assertEqual(s["puc19_mapped_share"], "0.00000000")


if __name__ == "__main__":
    unittest.main()
