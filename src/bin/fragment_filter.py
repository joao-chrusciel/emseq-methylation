#!/usr/bin/env python3
"""Fragment-level read filter for EM-seq alignments.

Two subcommands:

scan    reads primary records (SAM text, AS and XS kept) and writes the read
        names of fragments to remove, with the reason for each and counts.
verify  checks the counts of the samtools pass that removed those fragments.

A fragment (one read name) is removed whole when any of its primary records
meets one of the rules:

(a) the record is mapped and XS - AS > xs_over_as (ties are kept; a record
    without AS or XS cannot trigger this rule, so the scan counts mapped
    primary records without AS, without XS and without YD, and QC_SUMMARY
    stops the run when any mapped primary record lacks AS or XS);
(b) the record is read 2 and is dark in sequencing orientation: the share of
    G is at least dark_min_g_fraction, or it starts with a run of at least
    dark_min_leading_g G. When a mapped record is reverse (flag 0x10) SEQ is
    the reverse complement of the read, so G in the read is C in SEQ and the
    leading run of the read is the trailing run of C in SEQ. An unmapped
    record can carry 0x10 copied from its mate while SEQ keeps the read's
    own orientation (bwa-meth 0.2.10 does this), so an unmapped read 2 is
    tested in both orientations.

The rationale is in docs/pipeline_notes.md#read-filter.
"""

import argparse
import gzip
import json
import sys
from fractions import Fraction

import emseq_sam

BIT_XS_R1 = 1
BIT_XS_R2 = 2
BIT_DARK_FRACTION = 4
BIT_DARK_RUN = 8
BIT_R2_UNMAPPED = 16
BIT_PROPER = 32

XS_BITS = BIT_XS_R1 | BIT_XS_R2
DARK_BITS = BIT_DARK_FRACTION | BIT_DARK_RUN

COUNT_ROWS = (
    "primary_records",
    "r1_records",
    "r2_records",
    "mapped_primary",
    "mapped_primary_missing_as",
    "mapped_primary_missing_xs",
    "mapped_primary_missing_yd",
    "fragments",
    "candidate_fragments",
    "dropped_fragments",
    "dropped_xs_only",
    "dropped_dark_only",
    "dropped_both",
    "dark_by_fraction",
    "dark_by_leading_run",
    "dark_r2_unmapped",
    "xs_on_r1",
    "xs_on_r2",
    "dropped_proper_pair",
    "dropped_not_proper_pair",
)


def g_profile(flag, seq):
    """Return (G count, leading G run) of the read in sequencing orientation."""
    if flag & 0x10:
        return seq.count(b"C"), len(seq) - len(seq.rstrip(b"C"))
    return seq.count(b"G"), len(seq) - len(seq.lstrip(b"G"))


class Rules:
    """The thresholds of the two rules, with exact arithmetic for the G share."""

    def __init__(self, xs_over_as, dark_min_g_fraction, dark_min_leading_g):
        frac = Fraction(str(dark_min_g_fraction))
        if not (0 < frac <= 1):
            raise emseq_sam.PipelineCheckError("dark_min_g_fraction must be in (0, 1], got %s" % dark_min_g_fraction)
        if int(dark_min_leading_g) < 1:
            raise emseq_sam.PipelineCheckError("dark_min_leading_g must be at least 1")
        self.xs_over_as = int(xs_over_as)
        self.frac_num = frac.numerator
        self.frac_den = frac.denominator
        self.min_leading_g = int(dark_min_leading_g)
        self.dark_min_g_fraction = str(dark_min_g_fraction)

    def bits(self, flag, seq, as_score, xs_score):
        """Return the reason bits that this primary record triggers (0 when none)."""
        bits = 0
        if not flag & 0x4 and as_score is not None and xs_score is not None:
            if xs_score - as_score > self.xs_over_as:
                bits |= BIT_XS_R1 if flag & 0x40 else BIT_XS_R2
        if flag & 0x80:
            if flag & 0x4:
                profiles = (g_profile(0, seq), g_profile(0x10, seq))
            else:
                profiles = (g_profile(flag, seq),)
            if any(g * self.frac_den >= self.frac_num * len(seq) for g, _run in profiles):
                bits |= BIT_DARK_FRACTION
            if any(run >= self.min_leading_g for _g, run in profiles):
                bits |= BIT_DARK_RUN
            if bits & DARK_BITS and flag & 0x4:
                bits |= BIT_R2_UNMAPPED
        return bits


def parse_tags(fields):
    """Return (AS, XS, whether YD is present) from the optional fields of a SAM record."""
    as_score = None
    xs_score = None
    has_yd = False
    for tag in fields[11:]:
        if tag.startswith(b"AS:i:"):
            as_score = int(tag[5:])
        elif tag.startswith(b"XS:i:"):
            xs_score = int(tag[5:])
        elif tag.startswith(b"YD:Z:"):
            has_yd = True
    return as_score, xs_score, has_yd


class ScanState:
    """Counts and dropped read names accumulated over a stream of primary records."""

    def __init__(self, rules):
        self.rules = rules
        self.primary = 0
        self.r1 = 0
        self.r2 = 0
        self.mapped = 0
        self.missing_as = 0
        self.missing_xs = 0
        self.missing_yd = 0
        self.dropped = {}

    def add(self, line):
        """Process one SAM line (bytes, no newline)."""
        fields = line.split(b"\t")
        if len(fields) < 11:
            raise emseq_sam.PipelineCheckError("SAM line with fewer than 11 fields: %r" % line[:200])
        qname = fields[0]
        flag = int(fields[1])
        if flag & 0x900:
            raise emseq_sam.PipelineCheckError(
                "secondary or supplementary record %s (flag %d) in the scan input; scan only primary records" % (qname.decode(), flag)
            )
        if not flag & 0x1:
            raise emseq_sam.PipelineCheckError("record %s is not paired (flag %d)" % (qname.decode(), flag))
        seq = fields[9]
        if seq == b"*" or not seq:
            raise emseq_sam.PipelineCheckError("record %s has no SEQ" % qname.decode())
        self.primary += 1
        if flag & 0x40 and not flag & 0x80:
            self.r1 += 1
        elif flag & 0x80 and not flag & 0x40:
            self.r2 += 1
        else:
            raise emseq_sam.PipelineCheckError("record %s is neither only read 1 nor only read 2 (flag %d)" % (qname.decode(), flag))
        as_score, xs_score, has_yd = parse_tags(fields)
        if not flag & 0x4:
            self.mapped += 1
            if as_score is None:
                self.missing_as += 1
            if xs_score is None:
                self.missing_xs += 1
            if not has_yd:
                self.missing_yd += 1
        bits = self.rules.bits(flag, seq, as_score, xs_score)
        if bits:
            if flag & 0x2:
                bits |= BIT_PROPER
            self.dropped[qname] = self.dropped.get(qname, 0) | bits

    def merge(self, other):
        """Add the counts and dropped names of another state, keeping first-seen order."""
        self.primary += other.primary
        self.r1 += other.r1
        self.r2 += other.r2
        self.mapped += other.mapped
        self.missing_as += other.missing_as
        self.missing_xs += other.missing_xs
        self.missing_yd += other.missing_yd
        for qname, bits in other.dropped.items():
            self.dropped[qname] = self.dropped.get(qname, 0) | bits


def summarise(state, enabled):
    """Return the count rows for a finished scan as an ordered list of (name, value)."""
    if state.r1 != state.r2:
        raise emseq_sam.PipelineCheckError("read 1 records (%d) differ from read 2 records (%d)" % (state.r1, state.r2))
    counts = dict.fromkeys(COUNT_ROWS, 0)
    counts["primary_records"] = state.primary
    counts["r1_records"] = state.r1
    counts["r2_records"] = state.r2
    counts["mapped_primary"] = state.mapped
    counts["mapped_primary_missing_as"] = state.missing_as
    counts["mapped_primary_missing_xs"] = state.missing_xs
    counts["mapped_primary_missing_yd"] = state.missing_yd
    counts["fragments"] = state.r1
    counts["candidate_fragments"] = len(state.dropped)
    counts["dropped_fragments"] = len(state.dropped) if enabled else 0
    for bits in state.dropped.values():
        xs = bits & XS_BITS
        dark = bits & DARK_BITS
        if xs and dark:
            counts["dropped_both"] += 1
        elif xs:
            counts["dropped_xs_only"] += 1
        else:
            counts["dropped_dark_only"] += 1
        if bits & BIT_DARK_FRACTION:
            counts["dark_by_fraction"] += 1
        if bits & BIT_DARK_RUN:
            counts["dark_by_leading_run"] += 1
        if bits & BIT_R2_UNMAPPED:
            counts["dark_r2_unmapped"] += 1
        if bits & BIT_XS_R1:
            counts["xs_on_r1"] += 1
        if bits & BIT_XS_R2:
            counts["xs_on_r2"] += 1
        if bits & BIT_PROPER:
            counts["dropped_proper_pair"] += 1
        else:
            counts["dropped_not_proper_pair"] += 1
    return [(k, counts[k]) for k in COUNT_ROWS]


def scan_stream(lines, rules):
    """Scan an iterable of SAM lines and return the state."""
    state = ScanState(rules)
    for line in lines:
        if line:
            state.add(line)
    return state


def _scan_region(job):
    bam, region, samtools, threshold_args = job
    rules = Rules(*threshold_args)
    stream = emseq_sam.SamStream(
        emseq_sam.view_args(samtools, bam, region=region, extra=["-F", "0x900", "--keep-tag", "AS,XS,YD"])
    )
    state = scan_stream(stream, rules)
    stream.close()
    tallies = (state.primary, state.r1, state.r2, state.mapped, state.missing_as, state.missing_xs, state.missing_yd)
    return region, tallies, list(state.dropped.items())


def scan_bam(bam, rules, threads, samtools="samtools"):
    """Scan an indexed BAM region by region in parallel and return the merged state."""
    regions, _total = emseq_sam.regions_with_records(bam, samtools)
    threshold_args = (rules.xs_over_as, rules.dark_min_g_fraction, rules.min_leading_g)
    jobs = [(bam, region, samtools, threshold_args) for region in regions]
    state = ScanState(rules)
    for _region, tallies, dropped in emseq_sam.ordered_map(_scan_region, jobs, threads):
        part = ScanState(rules)
        part.primary, part.r1, part.r2, part.mapped, part.missing_as, part.missing_xs, part.missing_yd = tallies
        part.dropped = dict(dropped)
        state.merge(part)
    return state


def write_scan_outputs(state, rules, enabled, drop_out, counts_out, reasons_out, sample):
    """Write the drop list, the reasons table and the scan counts."""
    with open(drop_out, "wb") as fh:
        if enabled:
            for qname in state.dropped:
                fh.write(qname + b"\n")
    with open(reasons_out, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(b"qname\txs_r1\txs_r2\tdark_fraction\tdark_run\tr2_unmapped\tproper_pair\n")
            for qname, bits in state.dropped.items():
                vals = [
                    1 if bits & BIT_XS_R1 else 0,
                    1 if bits & BIT_XS_R2 else 0,
                    1 if bits & BIT_DARK_FRACTION else 0,
                    1 if bits & BIT_DARK_RUN else 0,
                    1 if bits & BIT_R2_UNMAPPED else 0,
                    1 if bits & BIT_PROPER else 0,
                ]
                gz.write(qname + b"\t" + "\t".join(str(v) for v in vals).encode() + b"\n")
    rows = [
        ("sample", sample),
        ("filter_enabled", 1 if enabled else 0),
        ("xs_over_as", rules.xs_over_as),
        ("dark_min_g_fraction", rules.dark_min_g_fraction),
        ("dark_min_leading_g", rules.min_leading_g),
    ] + summarise(state, enabled)
    with open(counts_out, "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in rows:
            fh.write("%s\t%s\n" % (key, value))
    return rows


def verify(scan_counts, pass2, idx_rows, removed_primary):
    """Return check rows (name, observed, expected, status) for the samtools pass that applied the drop list."""
    dropped = int(scan_counts["dropped_fragments"])
    processed = int(pass2["records_processed"])
    accepted = int(pass2["records_filter_accepted"])
    rejected = int(pass2["records_filter_rejected"])
    idx_total = sum(m + u for _n, _l, m, u in idx_rows)
    checks = [
        ("removed_primary_equals_twice_dropped", removed_primary, 2 * dropped),
        ("pass2_processed_equals_idxstats_total", processed, idx_total),
        ("pass2_accepted_plus_rejected", accepted + rejected, processed),
    ]
    if int(scan_counts["filter_enabled"]) == 0:
        checks.append(("disabled_filter_rejects_nothing", rejected, 0))
    return [(name, obs, exp, "PASS" if obs == exp else "FAIL") for name, obs, exp in checks]


def cmd_scan(args):
    rules = Rules(args.xs_over_as, args.dark_min_g_fraction, args.dark_min_leading_g)
    if args.bam:
        state = scan_bam(args.bam, rules, args.threads, args.samtools)
    else:
        state = scan_stream((line.rstrip(b"\n") for line in sys.stdin.buffer), rules)
    write_scan_outputs(state, rules, args.enabled, args.drop_out, args.counts_out, args.reasons_out, args.sample)


def cmd_verify(args):
    scan_counts = emseq_sam.read_tsv_pairs(args.scan)
    with open(args.pass2) as fh:
        pass2 = json.load(fh)
    idx_rows = emseq_sam.idxstats_file(args.idxstats)
    checks = verify(scan_counts, pass2, idx_rows, int(args.removed_primary))
    with open(args.out, "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in scan_counts.items():
            fh.write("%s\t%s\n" % (key, value))
        for key in ("records_processed", "records_filter_accepted", "records_filter_rejected"):
            fh.write("pass2_%s\t%s\n" % (key, pass2[key]))
        fh.write("removed_primary_records\t%d\n" % int(args.removed_primary))
        for name, obs, exp, status in checks:
            fh.write("check_%s\t%s (observed %s, expected %s)\n" % (name, status, obs, exp))
    failed = [c for c in checks if c[3] != "PASS"]
    if failed:
        emseq_sam.stop("; ".join("%s observed %s expected %s" % (n, o, e) for n, o, e, _s in failed))


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    scan = sub.add_parser("scan", help="find the fragments to remove")
    scan.add_argument("--bam", help="indexed BAM scanned region by region; without it SAM lines are read from standard input")
    scan.add_argument("--threads", type=int, default=1)
    scan.add_argument("--samtools", default="samtools")
    scan.add_argument("--sample", required=True)
    scan.add_argument("--xs-over-as", type=int, required=True)
    scan.add_argument("--dark-min-g-fraction", required=True)
    scan.add_argument("--dark-min-leading-g", type=int, required=True)
    group = scan.add_mutually_exclusive_group(required=True)
    group.add_argument("--enabled", dest="enabled", action="store_true")
    group.add_argument("--disabled", dest="enabled", action="store_false")
    scan.add_argument("--drop-out", required=True)
    scan.add_argument("--counts-out", required=True)
    scan.add_argument("--reasons-out", required=True)
    scan.set_defaults(func=cmd_scan)
    ver = sub.add_parser("verify", help="check the counts of the pass that removed the fragments")
    ver.add_argument("--scan", required=True)
    ver.add_argument("--pass2", required=True)
    ver.add_argument("--idxstats", required=True)
    ver.add_argument("--removed-primary", required=True)
    ver.add_argument("--out", required=True)
    ver.set_defaults(func=cmd_verify)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        args.func(args)
    except emseq_sam.PipelineCheckError as exc:
        emseq_sam.stop(str(exc))


if __name__ == "__main__":
    main()
