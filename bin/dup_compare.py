#!/usr/bin/env python3
"""Agreement between Parabricks and Picard duplicate flags on the same records.

The aligned BAM carries the Parabricks duplicate flags. After the fragment
filter removes the dropped read names (and clears 0x400), Picard marks
duplicates again. Both files keep the input order, so the primary records of
the aligned BAM minus the dropped names and the primary records of the Picard
BAM are read region by region in lockstep; each pair of records must have the
same read name, read number, contig and position.

The output is a metric/value TSV with the 2x2 table of duplicate flags over
three sets of primary records: all of them, the mapped ones, and the ones
MethylDackel extract reads (mapped with a mapped mate, properly paired, not
QC-fail, MAPQ at least --min-mapq); the agreement share of each; the Jaccard index among
records flagged by either tool; and an approximate count of Parabricks-only
duplicates whose duplicate set had its representative removed by the filter.

That last count matters because Parabricks marks before the filter: when the
filter removes the record that Parabricks kept as the representative of a
duplicate set (a dark read 2 is called as high-quality G, so it can win the
sum of base qualities), the set's duplicates stay flagged and that coverage is
lost. The duplicate set is approximated by a key of one end: contig,
unclipped 5' position, strand, mate contig and mate position (PNEXT, not the
mate's unclipped end, because the mate's CIGAR is not on the record). A
Parabricks-only record counts when a removed record that Parabricks did not
flag has the same key. Which metric decides the switch to Parabricks marking
is open (docs/pipeline_notes.md#markdup).
"""

import argparse
import os
import re

import emseq_sam

CIGAR_OP = re.compile(rb"(\d+)([MIDNSHP=X])")
TABLES = (("", "all"), ("m_", "mapped"), ("u_", "used"))


def five_prime(flag, pos, cigar):
    """Return the unclipped 5' position (1-based) of a mapped record."""
    ops = [(int(n), op) for n, op in CIGAR_OP.findall(cigar)]
    if flag & 0x10:
        end = pos - 1
        for n, op in ops:
            if op in b"MDN=X":
                end += n
        for n, op in reversed(ops):
            if op not in b"SH":
                break
            end += n
        return end
    start = pos
    for n, op in ops:
        if op not in b"SH":
            break
        start -= n
    return start


def set_key(f):
    """Approximate duplicate-set key of one mapped record split into at least 9 fields."""
    flag = int(f[1])
    return (f[2], five_prime(flag, int(f[3]), f[5]), bool(flag & 0x10), f[2] if f[6] == b"=" else f[6], f[7], bool(flag & 0x20))


def used_by_methyldackel(f, min_mapq):
    flag = int(f[1])
    return bool(flag & 0x2) and not flag & 0xC and not flag & 0x200 and int(f[4]) >= min_mapq


def empty_counts():
    counts = {}
    for p, _label in TABLES:
        for k in ("both", "pb_only", "picard_only", "neither"):
            counts[p + k] = 0
    counts["pb_only_with_removed_representative"] = 0
    return counts


def tally(a_lines, b_lines, min_mapq=10, removed_representatives=frozenset()):
    """Return the 2x2 counts for two lockstep record streams."""
    counts = empty_counts()
    n = 0
    ia = iter(a_lines)
    ib = iter(b_lines)
    while True:
        la = next(ia, None)
        lb = next(ib, None)
        if la is None and lb is None:
            break
        if la is None or lb is None:
            raise emseq_sam.PipelineCheckError("record streams have different lengths after %d records" % n)
        fa = la.split(b"\t", 9)
        fb = lb.split(b"\t", 4)
        flag_a = int(fa[1])
        flag_b = int(fb[1])
        if fa[0] != fb[0] or (flag_a & 0xC0) != (flag_b & 0xC0) or fa[2] != fb[2] or fa[3] != fb[3]:
            raise emseq_sam.PipelineCheckError(
                "record %d differs in name, read number or position: %s %d %s %s vs %s %d %s %s"
                % (n + 1, fa[0].decode(), flag_a, fa[2].decode(), fa[3].decode(), fb[0].decode(), flag_b, fb[2].decode(), fb[3].decode())
            )
        n += 1
        da = bool(flag_a & 0x400)
        db = bool(flag_b & 0x400)
        key = "both" if da and db else "pb_only" if da else "picard_only" if db else "neither"
        counts[key] += 1
        if not flag_a & 0x4:
            counts["m_" + key] += 1
            if key == "pb_only" and removed_representatives and set_key(fa) in removed_representatives:
                counts["pb_only_with_removed_representative"] += 1
        if used_by_methyldackel(fa, min_mapq):
            counts["u_" + key] += 1
    return n, counts


def representatives(lines):
    """Return the set keys of the removed records that Parabricks did not flag as duplicates."""
    keys = set()
    for line in lines:
        f = line.split(b"\t", 9)
        flag = int(f[1])
        if not flag & 0x4 and not flag & 0x400:
            keys.add(set_key(f))
    return keys


def _tally_region(job):
    samtools, aligned, drop, markdup, region, min_mapq = job
    reps = set()
    if os.path.getsize(drop) > 0:
        sr = emseq_sam.SamStream(emseq_sam.view_args(samtools, aligned, region=region, extra=["-F", "0x900", "--keep-tag", "RG", "-N", drop]))
        try:
            reps = representatives(sr)
            sr.close()
        finally:
            sr.proc.stdout.close()
            sr.proc.wait()
    extra_a = ["-F", "0x900", "--keep-tag", "RG", "-N", "^" + drop]
    extra_b = ["-F", "0x900", "--keep-tag", "RG"]
    sa = emseq_sam.SamStream(emseq_sam.view_args(samtools, aligned, region=region, extra=extra_a))
    sb = emseq_sam.SamStream(emseq_sam.view_args(samtools, markdup, region=region, extra=extra_b))
    try:
        try:
            n, counts = tally(sa, sb, min_mapq, reps)
        except emseq_sam.PipelineCheckError as exc:
            raise emseq_sam.PipelineCheckError("%s: %s" % (region, exc))
        sa.close()
        sb.close()
    finally:
        for s in (sa, sb):
            s.proc.stdout.close()
            s.proc.wait()
    return n, counts


def ratio(num, den):
    return "%.6f" % (num / den) if den else "NA"


def metrics(n, counts, min_mapq=10):
    """Return the output rows from the summed counts."""
    total_m = sum(counts["m_" + k] for k in ("both", "pb_only", "picard_only", "neither"))
    total_u = sum(counts["u_" + k] for k in ("both", "pb_only", "picard_only", "neither"))
    either = counts["both"] + counts["pb_only"] + counts["picard_only"]
    rows = [("primary_records", n)]
    rows += [(k, counts[k]) for k in ("both", "pb_only", "picard_only", "neither")]
    rows.append(("agreement_all_primary", ratio(counts["both"] + counts["neither"], n)))
    rows.append(("mapped_primary_records", total_m))
    rows += [("mapped_" + k, counts["m_" + k]) for k in ("both", "pb_only", "picard_only", "neither")]
    rows.append(("agreement_mapped_primary", ratio(counts["m_both"] + counts["m_neither"], total_m)))
    rows.append(("used_min_mapq", min_mapq))
    rows.append(("used_primary_records", total_u))
    rows += [("used_" + k, counts["u_" + k]) for k in ("both", "pb_only", "picard_only", "neither")]
    rows.append(("agreement_used_primary", ratio(counts["u_both"] + counts["u_neither"], total_u)))
    rows.append(("jaccard_flagged_by_either", ratio(counts["both"], either)))
    rows.append(("jaccard_used_flagged_by_either", ratio(counts["u_both"], counts["u_both"] + counts["u_pb_only"] + counts["u_picard_only"])))
    rows.append(("pb_duplicate_share", ratio(counts["both"] + counts["pb_only"], n)))
    rows.append(("picard_duplicate_share", ratio(counts["both"] + counts["picard_only"], n)))
    rows.append(("pb_only_with_removed_representative_approx", counts["pb_only_with_removed_representative"]))
    rows.append(("pb_only_with_removed_representative_share_of_pb_only", ratio(counts["pb_only_with_removed_representative"], counts["m_pb_only"])))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--aligned", required=True)
    parser.add_argument("--drop", required=True)
    parser.add_argument("--markdup", required=True)
    parser.add_argument("--min-mapq", type=int, default=10)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    try:
        regions_a, _ = emseq_sam.regions_with_records(args.aligned, args.samtools)
        regions_b, _ = emseq_sam.regions_with_records(args.markdup, args.samtools)
        extra = sorted(set(regions_b) - set(regions_a))
        if extra:
            raise emseq_sam.PipelineCheckError("the Picard BAM has records on contigs without records in the aligned BAM: %s" % ", ".join(extra))
        jobs = [(args.samtools, args.aligned, args.drop, args.markdup, r, args.min_mapq) for r in regions_a]
        total = 0
        summed = empty_counts()
        for n, counts in emseq_sam.ordered_map(_tally_region, jobs, args.threads):
            total += n
            for k, v in counts.items():
                summed[k] += v
    except emseq_sam.PipelineCheckError as exc:
        emseq_sam.stop(str(exc))
    with open(args.out, "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in metrics(total, summed, args.min_mapq):
            fh.write("%s\t%s\n" % (key, value))


if __name__ == "__main__":
    main()
