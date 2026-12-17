#!/usr/bin/env python3
"""Simulate directional EM-seq read pairs on the toy reference, with a truth table.

Model (test data only, never real data):

- fragments of a gauss(300, 80) length (60 to 700 bp) from the original top
  (OT) or original bottom (OB) strand, chosen at random;
- conversion: every C of the fragment strand reads as T, except a C of a CpG
  that is methylated on that molecule; CpG methylation probability is
  METHYLATED_P inside phage_lambda[METHYLATED_START:METHYLATED_END], 1.0 on
  plasmid_puc19c and 0 elsewhere; CH is never methylated;
- R1 is the first 150 bases of the converted strand; R2 is a 15-base poly(C)
  head (the library tail that --clip_R2 15 removes) followed by the first
  135 bases of the reverse complement; inserts shorter than the read length
  read into the Illumina adapter;
- planted cases, each a share of all pairs: dark_all_g (R2 is 150 G),
  dark_run (12 G right after the head), decoy_chimera (R1 from lambda near
  the copied segment, R2 from the mutated copy on toy_decoy, so that it is
  rescued next to R1 with XS > AS), short_insert (10 to 18 bp, removed by
  Trim Galore), decoy (ordinary toy_decoy fragments), puc19.

Outputs <out>/<sample>_1.fq.gz, <sample>_2.fq.gz (gzip with mtime 0) and
<out>/truth.tsv (qname, kind, contig, start, length, strand).
"""

import argparse
import gzip
import os
import random

import make_toy_reference as mtr

READ_LEN = 150
HEAD = "C" * 15
ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTATGCCGTCTTCTGCTTG" + "A" * 120
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT" + "A" * 120
METHYLATED_START = 10000
METHYLATED_END = 20000
METHYLATED_P = 0.8
COMP = str.maketrans("ACGTN", "TGCAN")
KIND_SHARES = (
    ("dark_all_g", 0.02),
    ("dark_run", 0.01),
    ("decoy_chimera", 0.02),
    ("short_insert", 0.005),
    ("decoy", 0.05),
    ("puc19", 0.06),
)


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    with open(path) as fh:
        return dict(mtr.fasta_records(fh.read()))


def meth_p(contig, pos):
    if contig == "plasmid_puc19c":
        return 1.0
    if contig == "phage_lambda" and METHYLATED_START <= pos < METHYLATED_END:
        return METHYLATED_P
    return 0.0


def convert_strand(contig, ref, start, length, strand, rnd, source=None):
    """Return the converted fragment strand (5' to 3') for top coordinates [start, start + length)."""
    seq = source if source is not None else ref
    if strand == "+":
        s = seq[start:start + length + 1]
        coord = [start + i for i in range(length)]
    else:
        lo = max(0, start - 1)
        s = revcomp(seq[lo:start + length])
        if start == 0:
            s = s + "N"
        coord = [start + length - 1 - i for i in range(length)]
    out = []
    for i in range(length):
        b = s[i]
        if b == "C":
            nxt = s[i + 1] if i + 1 < len(s) else "N"
            if nxt == "G" and rnd.random() < meth_p(contig, coord[i]):
                out.append("C")
            else:
                out.append("T")
        else:
            out.append(b)
    return "".join(out)


def reads_from(conv):
    """Return (R1, R2) for a converted fragment strand."""
    r1 = (conv + ADAPTER_R1)[:READ_LEN]
    r2 = (HEAD + revcomp(conv) + ADAPTER_R2)[:READ_LEN]
    return r1, r2


def fragment_length(rnd):
    return max(60, min(700, int(rnd.gauss(300, 80))))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ref", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--pairs", type=int, default=20000)
    parser.add_argument("--seed", type=int, default=20261107)
    args = parser.parse_args(argv)
    refs = read_fasta(args.ref)
    lam = refs["phage_lambda"]
    decoy = refs["toy_decoy"]
    puc = refs["plasmid_puc19c"]
    rnd = random.Random(args.seed)
    os.makedirs(args.out_dir, exist_ok=False)
    kinds = []
    for kind, share in KIND_SHARES:
        kinds += [kind] * int(round(share * args.pairs))
    kinds += ["lambda"] * (args.pairs - len(kinds))
    rnd.shuffle(kinds)
    p1 = os.path.join(args.out_dir, "%s_1.fq.gz" % args.sample)
    p2 = os.path.join(args.out_dir, "%s_2.fq.gz" % args.sample)
    q = "I" * READ_LEN
    with open(p1, "wb") as raw1, open(p2, "wb") as raw2, open(os.path.join(args.out_dir, "truth.tsv"), "w") as truth:
        f1 = gzip.GzipFile(filename="", mode="wb", fileobj=raw1, mtime=0)
        f2 = gzip.GzipFile(filename="", mode="wb", fileobj=raw2, mtime=0)
        truth.write("qname\tkind\tcontig\tstart\tlength\tstrand\n")
        for k, kind in enumerate(kinds):
            name = "r%06d" % (k + 1)
            strand = rnd.choice("+-")
            if kind == "puc19":
                contig, ref = "plasmid_puc19c", puc
            elif kind == "decoy":
                contig, ref = "toy_decoy", decoy
            else:
                contig, ref = "phage_lambda", lam
            if kind == "short_insert":
                length = rnd.randint(10, 18)
            elif kind == "decoy_chimera":
                length = rnd.randint(250, 350)
                strand = "+"
            else:
                length = fragment_length(rnd)
                if kind in ("dark_all_g", "dark_run"):
                    length = max(length, 160)
            length = min(length, len(ref) - 2)
            if kind == "decoy_chimera":
                end = rnd.randint(mtr.COPY_START + 150, mtr.COPY_END - 1)
                start = end - length
                conv_lam = convert_strand(contig, lam, start, length, "+", rnd)
                r1 = conv_lam[:READ_LEN]
                off = mtr.DECOY_COPY_AT - mtr.COPY_START
                conv_dec = convert_strand("toy_decoy", decoy, start + off, length, "+", rnd)
                r2 = (HEAD + revcomp(conv_dec))[:READ_LEN]
            else:
                start = rnd.randint(1, len(ref) - length - 1)
                conv = convert_strand(contig, ref, start, length, strand, rnd)
                r1, r2 = reads_from(conv)
                if kind == "dark_all_g":
                    r2 = "G" * READ_LEN
                elif kind == "dark_run":
                    r2 = (HEAD + "G" * 12 + revcomp(conv))[:READ_LEN]
            f1.write(("@%s 1:N:0:ACGTACGT\n%s\n+\n%s\n" % (name, r1, q[: len(r1)])).encode())
            f2.write(("@%s 2:N:0:ACGTACGT\n%s\n+\n%s\n" % (name, r2, q[: len(r2)])).encode())
            truth.write("%s\t%s\t%s\t%d\t%d\t%s\n" % (name, kind, contig, start, length, strand))
        f1.close()
        f2.close()
    print("simulated %d pairs into %s" % (len(kinds), args.out_dir))


if __name__ == "__main__":
    main()
