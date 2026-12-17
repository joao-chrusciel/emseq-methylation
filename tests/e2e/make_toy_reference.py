#!/usr/bin/env python3
"""Build the toy reference of the end-to-end test.

The toy reference holds three contigs:

phage_lambda    the committed spike-in, references/spikeins/phage_lambda.fa
plasmid_puc19c  the committed spike-in, references/spikeins/plasmid_puc19c.fa
toy_decoy       a synthetic contig: seeded random sequence carrying, at
                DECOY_COPY_AT, a copy of phage_lambda[COPY_START:COPY_END]
                with complement substitutions (A<->T, C<->G) at a fixed
                rate, so that reads from the copy fit the copy better than
                lambda after either bisulfite-style conversion

It writes <out>/toy.fa, toy.fa.fai, toy.contigs.tsv (name, length, role) and
<out>/BwamethIndex/ with a hard link of toy.fa and its bwameth.py index. Test
data only; never used as real data.
"""

import argparse
import os
import random
import subprocess

COPY_START = 30000
COPY_END = 32000
DECOY_LENGTH = 20000
DECOY_COPY_AT = 5000
SWAP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def fasta_records(text):
    name = None
    seq = []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq).upper()
            name = line[1:].split()[0]
            seq = []
        elif line:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq).upper()


def make_decoy(lam, rate, rnd):
    """Return the decoy sequence and the list of mutated decoy offsets."""
    base = [rnd.choice("ACGT") for _ in range(DECOY_LENGTH)]
    copy = list(lam[COPY_START:COPY_END])
    mutated = []
    for i, b in enumerate(copy):
        if b in SWAP and rnd.random() < rate:
            copy[i] = SWAP[b]
            mutated.append(DECOY_COPY_AT + i)
    base[DECOY_COPY_AT:DECOY_COPY_AT + len(copy)] = copy
    return "".join(base), mutated


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(">%s\n" % name)
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--spikeins-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "references", "spikeins"))
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--seed", type=int, default=20261107)
    parser.add_argument("--copy-mutation-rate", type=float, default=0.025)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--bwameth", default="bwameth.py")
    args = parser.parse_args(argv)
    os.makedirs(os.path.join(args.out_dir, "BwamethIndex"), exist_ok=False)
    recs = {}
    for name in ("phage_lambda", "plasmid_puc19c"):
        with open(os.path.join(args.spikeins_dir, name + ".fa")) as fh:
            recs.update(fasta_records(fh.read()))
    if set(recs) != {"phage_lambda", "plasmid_puc19c"} or len(recs["phage_lambda"]) != 48502 or len(recs["plasmid_puc19c"]) != 2686:
        raise SystemExit("STOP the spike-ins in %s are not lambda (48502) and pUC19 (2686)" % args.spikeins_dir)
    rnd = random.Random(args.seed)
    decoy, mutated = make_decoy(recs["phage_lambda"], args.copy_mutation_rate, rnd)
    fa = os.path.join(args.out_dir, "toy.fa")
    write_fasta(fa, [("phage_lambda", recs["phage_lambda"]), ("plasmid_puc19c", recs["plasmid_puc19c"]), ("toy_decoy", decoy)])
    subprocess.run([args.samtools, "faidx", fa], check=True)
    with open(os.path.join(args.out_dir, "toy.contigs.tsv"), "w") as fh:
        fh.write("name\tlength\trole\n")
        fh.write("phage_lambda\t%d\tspike-in\n" % len(recs["phage_lambda"]))
        fh.write("plasmid_puc19c\t%d\tspike-in\n" % len(recs["plasmid_puc19c"]))
        fh.write("toy_decoy\t%d\tassembled-molecule\n" % len(decoy))
    with open(os.path.join(args.out_dir, "toy_decoy_mutations.tsv"), "w") as fh:
        fh.write("decoy_offset\n")
        for m in mutated:
            fh.write("%d\n" % m)
    idx_fa = os.path.join(args.out_dir, "BwamethIndex", "toy.fa")
    os.link(fa, idx_fa)
    env = dict(os.environ)
    env["BWA_METH_SKIP_TIME_CHECKS"] = "1"
    subprocess.run([args.bwameth, "index", idx_fa], check=True, env=env)
    for suffix in ("", ".amb", ".ann", ".bwt", ".pac", ".sa"):
        if not os.path.isfile(idx_fa + ".bwameth.c2t" + suffix):
            raise SystemExit("STOP bwameth.py index did not write %s" % (idx_fa + ".bwameth.c2t" + suffix))
    print("toy reference %s: %d decoy substitutions in the lambda copy" % (fa, len(mutated)))


if __name__ == "__main__":
    main()
