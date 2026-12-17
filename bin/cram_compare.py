#!/usr/bin/env python3
"""Record-by-record lossless check of a CRAM against the BAM it was written from.

For each pair (label, BAM, CRAM) both files are read with samtools view
--no-PG, region by region, in lockstep. The unplaced unmapped records
(region '*') of the CRAM are read by a pass over the whole file with the
filter rname=="*", not through its index: with more than one container of
such records, htslib 1.22.1 and 1.24 return only the last one for the
region '*' of a CRAM (seen on a real run, 2026-11-09). Every record must have the same 11
fixed SAM fields and the same set of optional tags (CRAM writing reorders
tags, so tags are sorted before comparing). The header must keep the same
@RG lines, the @HD sort order and the @SQ names and lengths; @PG lines and
the M5 and UR tags that CRAM adds to @SQ are not compared.

The output TSV has one row per pair with the record counts, the first
mismatch, and a SHA-256 of the canonical record stream of each file. The
script exits non-zero when any pair differs. See docs/pipeline_notes.md#cram.
"""

import argparse
import hashlib

import emseq_sam


def header_signature(path, samtools, reference):
    """Return the comparable header lines: @HD, @RG and @SQ (SN and LN only)."""
    args = [samtools, "view", "-H", "--no-PG"]
    if reference:
        args += ["-T", reference]
    text = emseq_sam.run_text(args + [path])
    out = []
    for line in text.splitlines():
        if line.startswith("@RG"):
            out.append(line)
        elif line.startswith("@HD"):
            keep = [f for f in line.split("\t")[1:] if f.startswith("SO:")]
            out.append("@HD\t" + "\t".join(keep))
        elif line.startswith("@SQ"):
            keep = [f for f in line.split("\t")[1:] if f.startswith("SN:") or f.startswith("LN:")]
            out.append("@SQ\t" + "\t".join(sorted(keep)))
    return out


def compare_streams(a_lines, b_lines):
    """Compare two iterables of SAM lines; return (n_a, n_b, first_mismatch, sha_a, sha_b)."""
    ha = hashlib.sha256()
    hb = hashlib.sha256()
    n_a = n_b = 0
    first = ""
    ia = iter(a_lines)
    ib = iter(b_lines)
    while True:
        la = next(ia, None)
        lb = next(ib, None)
        if la is None and lb is None:
            break
        ca = cb = None
        if la is not None:
            n_a += 1
            ca = emseq_sam.canonical_record(la)
            ha.update(ca + b"\n")
        if lb is not None:
            n_b += 1
            cb = emseq_sam.canonical_record(lb)
            hb.update(cb + b"\n")
        if not first and ca != cb:
            if ca is None:
                first = "record %d: only in the CRAM: %s" % (n_b, cb[:300].decode(errors="replace"))
            elif cb is None:
                first = "record %d: only in the BAM: %s" % (n_a, ca[:300].decode(errors="replace"))
            else:
                fa = ca.split(b"\t")
                fb = cb.split(b"\t")
                diff = [i for i in range(max(len(fa), len(fb))) if i >= len(fa) or i >= len(fb) or fa[i] != fb[i]]
                first = "record %d (%s): field %d differs: %r vs %r" % (
                    n_a,
                    fa[0].decode(errors="replace"),
                    diff[0] + 1,
                    fa[diff[0]][:100] if diff[0] < len(fa) else b"",
                    fb[diff[0]][:100] if diff[0] < len(fb) else b"",
                )
    return n_a, n_b, first, ha.hexdigest(), hb.hexdigest()


UNPLACED = "*"
UNPLACED_FILTER = 'rname=="*"'


def _compare_region(job):
    samtools, bam, cram, reference, region, threads = job
    sa = emseq_sam.SamStream(emseq_sam.view_args(samtools, bam, region=region))
    if region == UNPLACED:
        cram_args = emseq_sam.view_args(samtools, cram, reference=reference, extra=["-@", str(threads), "-e", UNPLACED_FILTER])
    else:
        cram_args = emseq_sam.view_args(samtools, cram, region=region, reference=reference)
    sb = emseq_sam.SamStream(cram_args)
    try:
        result = compare_streams(sa, sb)
        sa.close()
        sb.close()
    finally:
        for s in (sa, sb):
            s.proc.stdout.close()
            s.proc.wait()
    return (region,) + result


def compare_pair(label, bam, cram, reference, threads, samtools="samtools"):
    """Compare one BAM and its CRAM; return a dict for the output row."""
    head_ok = header_signature(bam, samtools, None) == header_signature(cram, samtools, reference)
    regions_b, total_b = emseq_sam.regions_with_records(bam, samtools)
    regions_c, total_c = emseq_sam.regions_with_records(cram, samtools)
    jobs = [(samtools, bam, cram, reference, r, threads) for r in regions_b]
    n_a = n_b = 0
    first = ""
    ha = hashlib.sha256()
    hb = hashlib.sha256()
    for region, ra, rb, rfirst, sa, sb in emseq_sam.ordered_map(_compare_region, jobs, threads):
        n_a += ra
        n_b += rb
        ha.update(("%s\t%d\t%s\n" % (region, ra, sa)).encode())
        hb.update(("%s\t%d\t%s\n" % (region, rb, sb)).encode())
        if rfirst and not first:
            first = "%s: %s" % (region, rfirst)
    problems = []
    if not head_ok:
        problems.append("header lines differ")
    if regions_b != regions_c:
        problems.append("contigs with records differ between BAM and CRAM")
    if n_a != total_b:
        problems.append("BAM records read by region %d differ from idxstats total %d" % (n_a, total_b))
    if n_b != total_c:
        problems.append("CRAM records read by region %d differ from idxstats total %d" % (n_b, total_c))
    if first:
        problems.append(first)
    return {
        "label": label,
        "bam": bam,
        "cram": cram,
        "bam_records": n_a,
        "cram_records": n_b,
        "header_equal": "yes" if head_ok else "no",
        "bam_canonical_sha256": ha.hexdigest(),
        "cram_canonical_sha256": hb.hexdigest(),
        "status": "PASS" if not problems and ha.hexdigest() == hb.hexdigest() else "FAIL",
        "first_problem": "; ".join(problems),
    }


COLUMNS = (
    "label",
    "bam",
    "cram",
    "bam_records",
    "cram_records",
    "header_equal",
    "bam_canonical_sha256",
    "cram_canonical_sha256",
    "status",
    "first_problem",
)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ref", required=True)
    parser.add_argument("--pair", nargs=3, action="append", metavar=("LABEL", "BAM", "CRAM"), required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    try:
        rows = [compare_pair(label, bam, cram, args.ref, args.threads, args.samtools) for label, bam, cram in args.pair]
    except emseq_sam.PipelineCheckError as exc:
        emseq_sam.stop(str(exc))
    with open(args.out, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            fh.write("\t".join(str(row[c]).replace("\t", " ") for c in COLUMNS) + "\n")
    bad = [r for r in rows if r["status"] != "PASS"]
    if bad:
        emseq_sam.stop("; ".join("%s: %s" % (r["label"], r["first_problem"] or "canonical digests differ") for r in bad))


if __name__ == "__main__":
    main()
