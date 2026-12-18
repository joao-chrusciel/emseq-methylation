#!/usr/bin/env python3
"""Which read end each integer of MethylDackel's --nOT and --nOB removes.

make   writes a synthetic contig (toy_ends, a CpG every 3 bases) and a SAM
       file of directional pairs in four windows: original top (OT) and
       original bottom (OB), each without and with 8 soft-clipped bases at
       the 5' end of read 2 in sequencing orientation. Read 1 and read 2 do
       not overlap, every CpG is methylated (C kept on OT, G kept on OB),
       MAPQ 60, base quality 40, YD tags as bwa-meth writes them, three
       copies of each pair. layout.json records every read's aligned span,
       orientation and soft clip.
check  reads the CpG bedGraph of a run without exclusion and of four runs
       with X at one integer position (A, B, C or D) and 0 elsewhere, the
       same value for --nOT and --nOB. For each strand, window and integer
       it reports which read lost calls, at which end (genome side and end
       of the read in sequencing orientation) and the bounds of the aligned
       span that the lost calls cover. It stops when a read has too few
       calls without exclusion, or when an integer removes calls from more
       or less than one end of one read in a window of its strand.

The data are synthetic and exist only for this test. The rationale and the
measured table are in docs/pipeline_notes.md#read-ends.
"""

import argparse
import json
import os
import random
import sys

CONTIG = "toy_ends"
LENGTH = 3000
READ = 100
FRAG = 400
CLIP = 8
COPIES = 3
WINDOWS = (("OT", "plain", 100), ("OT", "clip", 800), ("OB", "plain", 1500), ("OB", "clip", 2200))
INTEGERS = ("A", "B", "C", "D")


def reference(seed):
    rnd = random.Random(seed)
    units = []
    while len(units) * 3 < LENGTH:
        units.append("CG" + rnd.choice("AT"))
    return "".join(units)[:LENGTH]


def record(name, flag, pos0, cigar, mate_pos0, tlen, seq, yd):
    return "\t".join([name, str(flag), CONTIG, str(pos0 + 1), "60", cigar, "=", str(mate_pos0 + 1), str(tlen), seq, "I" * len(seq), "YD:Z:" + yd])


def layout_window(ref, strand, kind, s):
    """Return the SAM lines and the read descriptions of one window."""
    lines = []
    reads = []
    left = (s, s + READ)
    right = (s + FRAG - READ, s + FRAG)
    for i in range(1, COPIES + 1):
        name = "%s_%s_%d" % (strand.lower(), kind, i)
        if strand == "OT":
            r2_span = (right[0], right[1] - CLIP) if kind == "clip" else right
            r2_cigar = "%dM%dS" % (READ - CLIP, CLIP) if kind == "clip" else "%dM" % READ
            r2_seq = ref[r2_span[0]:r2_span[1]] + ("A" * CLIP if kind == "clip" else "")
            tlen = r2_span[1] - left[0]
            lines.append(record(name, 99, left[0], "%dM" % READ, r2_span[0], tlen, ref[left[0]:left[1]], "f"))
            lines.append(record(name, 147, r2_span[0], r2_cigar, left[0], -tlen, r2_seq, "f"))
            if i == 1:
                reads.append({"read": 1, "span": list(left), "reverse": False, "soft_clip_5p": 0})
                reads.append({"read": 2, "span": list(r2_span), "reverse": True, "soft_clip_5p": CLIP if kind == "clip" else 0})
        else:
            r2_span = (left[0] + CLIP, left[1]) if kind == "clip" else left
            r2_cigar = "%dS%dM" % (CLIP, READ - CLIP) if kind == "clip" else "%dM" % READ
            r2_seq = ("A" * CLIP if kind == "clip" else "") + ref[r2_span[0]:r2_span[1]]
            tlen = right[1] - r2_span[0]
            lines.append(record(name, 163, r2_span[0], r2_cigar, right[0], tlen, r2_seq, "r"))
            lines.append(record(name, 83, right[0], "%dM" % READ, r2_span[0], -tlen, ref[right[0]:right[1]], "r"))
            if i == 1:
                reads.append({"read": 1, "span": list(right), "reverse": True, "soft_clip_5p": 0})
                reads.append({"read": 2, "span": list(r2_span), "reverse": False, "soft_clip_5p": CLIP if kind == "clip" else 0})
    return lines, reads


def cmd_make(args):
    os.makedirs(args.out_dir, exist_ok=True)
    ref = reference(args.seed)
    with open(os.path.join(args.out_dir, "toy_ends.fa"), "w") as fh:
        fh.write(">%s\n" % CONTIG)
        for i in range(0, len(ref), 60):
            fh.write(ref[i:i + 60] + "\n")
    sam = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:%s\tLN:%d" % (CONTIG, LENGTH)]
    windows = []
    for strand, kind, s in WINDOWS:
        lines, reads = layout_window(ref, strand, kind, s)
        sam += lines
        windows.append({"strand": strand, "kind": kind, "start": s, "reads": reads})
    with open(os.path.join(args.out_dir, "toy_ends.sam"), "w") as fh:
        fh.write("\n".join(sam) + "\n")
    with open(os.path.join(args.out_dir, "layout.json"), "w") as fh:
        json.dump({"contig": CONTIG, "copies": COPIES, "clip": CLIP, "windows": windows}, fh, indent=1)
    sys.stdout.write("wrote %s: %d windows, %d records\n" % (args.out_dir, len(windows), len(sam) - 2))


def calls(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == CONTIG:
                out[int(f[1])] = int(f[4]) + int(f[5])
    return out


def describe(lost, kept, span, reverse, x):
    """Return (genome side, read end, min and max aligned bases excluded), or None when ambiguous."""
    a, b = span
    near_left = all(p - a < x + 3 for p in lost)
    near_right = all(b - 1 - p < x + 3 for p in lost)
    if near_left == near_right:
        return None
    if near_left:
        lo = max(lost) - a + 1
        after = [p for p in kept if p > max(lost)]
        hi = (min(after) - a) if after else b - a
        side = "left"
    else:
        lo = b - min(lost)
        before = [p for p in kept if p < min(lost)]
        hi = (b - 1 - max(before)) if before else b - a
        side = "right"
    end = ("5'" if side == "left" else "3'") if not reverse else ("3'" if side == "left" else "5'")
    return side, end, lo, hi


def cmd_check(args):
    with open(args.layout) as fh:
        lay = json.load(fh)
    base = calls(args.base)
    runs = {}
    for item in args.run:
        k, path = item.split("=", 1)
        if k not in INTEGERS:
            raise SystemExit("STOP --run takes A=, B=, C= or D=, not %r" % item)
        runs[k] = calls(path)
    problems = []
    rows = []
    for w in lay["windows"]:
        for r in w["reads"]:
            a, b = r["span"]
            n = sum(1 for p in base if a <= p < b)
            if n < 20:
                problems.append("%s %s read %d has %d calls without exclusion" % (w["strand"], w["kind"], r["read"], n))
        for k in INTEGERS:
            got = runs.get(k)
            if got is None:
                problems.append("no run for integer %s" % k)
                continue
            hits = []
            for r in w["reads"]:
                a, b = r["span"]
                in_span = sorted(p for p in base if a <= p < b)
                lost = [p for p in in_span if p not in got]
                kept = [p for p in in_span if p in got]
                changed = [p for p in in_span if p in got and got[p] != base[p]]
                if changed:
                    problems.append("%s %s integer %s changed the depth of read %d without removing it" % (w["strand"], w["kind"], k, r["read"]))
                if lost:
                    d = describe(lost, kept, r["span"], r["reverse"], args.x)
                    hits.append((r, d, len(lost)))
            if len(hits) != 1 or hits[0][1] is None:
                problems.append("%s %s integer %s removed calls from %s" % (w["strand"], w["kind"], k, [(h[0]["read"], h[1]) for h in hits] or "no read"))
                continue
            r, (side, end, lo, hi), nl = hits[0]
            rows.append((w["strand"], k, w["kind"], r["read"], "reverse" if r["reverse"] else "forward", end, side, r["soft_clip_5p"], lo, hi, nl))
    with open(args.out, "w") as fh:
        fh.write("strand\tinteger\twindow\tread\torientation\tread_end\tgenome_side\tsoft_clip_5p\texcluded_aligned_min\texcluded_aligned_max\tlost_calls\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")
    for row in rows:
        sys.stdout.write("%s --n%s integer %s, %s window: read %s (%s), %s end, genome %s; soft clip at 5' %s; aligned bases excluded %s to %s (%s calls)\n" % (row[0], row[0], row[1], row[2], row[3], row[4], row[5], row[6], row[7], row[8], row[9], row[10]))
    if problems:
        for p in problems:
            sys.stderr.write("PROBLEM %s\n" % p)
        sys.stderr.write("STOP the read-end measurement is not well defined\n")
        sys.exit(1)
    sys.stdout.write("DONE read-end table written to %s\n" % args.out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    mk = sub.add_parser("make")
    mk.add_argument("--out-dir", required=True)
    mk.add_argument("--seed", type=int, default=20261107)
    mk.set_defaults(func=cmd_make)
    ck = sub.add_parser("check")
    ck.add_argument("--layout", required=True)
    ck.add_argument("--base", required=True)
    ck.add_argument("--run", action="append", required=True, help="INTEGER=bedGraph, for example C=run_C_CpG.bedGraph")
    ck.add_argument("--x", type=int, required=True)
    ck.add_argument("--out", required=True)
    ck.set_defaults(func=cmd_check)
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
