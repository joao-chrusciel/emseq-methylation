#!/usr/bin/env python3
"""Integrity gates of one sample run; any failure stops the run.

The gates check that the counts of consecutive steps agree, not data quality:

trim        R1 and R2 reports agree on pair validation, each report's reads
            written equals the pairs kept (pairs analyzed - pairs removed),
            and the clips applied are the ones the run asked for
aligned     the aligner kept every trimmed pair: primary records = 2 x pairs
            written, read 1 = read 2
filter      the scan saw every primary record and the removal pass every record;
            every mapped primary record carries AS and XS, without which the
            XS > AS rule cannot act (YD presence is recorded as INFO)
final       final primary records = aligned primary - removed primary records
cram        every CRAM check passed
calls       every assembled chromosome and every spike-in with mapped reads in
            the final BAM has CpG calls, except the contigs named in
            --calls-skip; CHG and CHH have calls

Trim Galore's poly-G and adapter auto-detection outcome, with the reads and
bases poly-G trimming removed from each read, is recorded as INFO.
See docs/pipeline_notes.md#qc.
"""

import argparse
import json

import emseq_sam

CALL_ROLES = ("assembled-molecule", "spike-in")


def parse_flagstat(path):
    """Return {label: total} from samtools flagstat text, adding QC-passed and QC-failed counts."""
    out = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or " + " not in line:
                continue
            left, rest = line.split(" + ", 1)
            right, label = rest.split(" ", 1)
            label = label.split(" (")[0].strip()
            out[label] = int(left) + int(right)
    for key in ("in total", "primary", "read1", "read2"):
        if key not in out:
            raise emseq_sam.PipelineCheckError("%s has no '%s' line" % (path, key))
    return out


def read_contigs(path):
    """Return [(name, role)] from the reference contigs table."""
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_name = header.index("name")
        i_role = header.index("role")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_name, i_role):
                rows.append((f[i_name], f[i_role]))
    return rows


def read_contig_calls(path):
    out = {}
    with open(path) as fh:
        fh.readline()
        for line in fh:
            contig, ctx, _lines, _m, _u, calls = line.rstrip("\n").split("\t")
            out[(contig, ctx)] = int(calls)
    return out


def read_cram_check(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


class Gates:
    def __init__(self):
        self.rows = []

    def check(self, name, observed, expected, note=""):
        status = "PASS" if observed == expected else "FAIL"
        self.rows.append((name, status, observed, expected, note))

    def info(self, name, value, note=""):
        self.rows.append((name, "INFO", value, "", note))

    def failed(self):
        return [r for r in self.rows if r[1] == "FAIL"]


def trim_gates(g, r1, r2, clip_r2, three_prime_clip_r1):
    """Add the trimming gates and return the number of pairs written."""
    g.check("trim_r1_report_is_read_1", r1.get("read_number"), 1)
    g.check("trim_r2_report_is_read_2", r2.get("read_number"), 2)
    pv1 = r1.get("pair_validation") or {}
    pv2 = r2.get("pair_validation") or {}
    g.check("trim_pair_validation_equal_in_both_reports", pv1 == pv2, True)
    pairs = int(pv1.get("pairs_analyzed", -1)) - int(pv1.get("pairs_removed", 0))
    g.info("trim_pairs_analyzed", pv1.get("pairs_analyzed"))
    g.info("trim_pairs_removed", pv1.get("pairs_removed"))
    g.info("trim_pairs_written", pairs)
    for label, rep in (("r1", r1), ("r2", r2)):
        rp = rep.get("read_processing") or {}
        g.check("trim_%s_reads_written_equals_pairs_written" % label, rp.get("reads_written"), pairs)
    exp_clip = clip_r2 if clip_r2 > 0 else None
    exp_3p = three_prime_clip_r1 if three_prime_clip_r1 > 0 else None
    for label, rep in (("r1", r1), ("r2", r2)):
        par = rep.get("parameters") or {}
        g.check("trim_%s_clip_r2" % label, par.get("clip_r2"), exp_clip)
        g.check("trim_%s_three_prime_clip_r1" % label, par.get("three_prime_clip_r1"), exp_3p)
        g.check("trim_%s_clip_r1_unset" % label, par.get("clip_r1"), None)
        g.check("trim_%s_three_prime_clip_r2_unset" % label, par.get("three_prime_clip_r2"), None)
        g.info("trim_%s_poly_g_enabled" % label, par.get("poly_g"), "Trim Galore auto-detection outcome unless forced")
        g.info("trim_%s_poly_g_reads_trimmed" % label, (rep.get("poly_g_trimming") or {}).get("reads_trimmed"))
        g.info("trim_%s_poly_g_bases_removed" % label, (rep.get("poly_g_trimming") or {}).get("bases_removed"),
               "on read 2 these are poly-C heads at the 5' end" if label == "r2" else "poly-G tails at the 3' end")
        g.info("trim_%s_adapters" % label, ",".join("%s:%s" % (a.get("name"), a.get("sequence")) for a in par.get("adapters") or []))
        g.info("trim_%s_version" % label, rep.get("trim_galore_version"))
    return pairs


def run_gates(args):
    g = Gates()
    pairs = None
    if args.tg_r1_json:
        with open(args.tg_r1_json) as fh:
            r1 = json.load(fh)
        with open(args.tg_r2_json) as fh:
            r2 = json.load(fh)
        pairs = trim_gates(g, r1, r2, args.clip_r2, args.three_prime_clip_r1)
    al = parse_flagstat(args.aligned_flagstat)
    fi = parse_flagstat(args.final_flagstat)
    if pairs is not None:
        g.check("aligned_primary_equals_twice_pairs_written", al["primary"], 2 * pairs)
        g.check("aligned_read1_equals_pairs_written", al["read1"], pairs)
    g.check("aligned_read1_equals_read2", al["read1"], al["read2"])
    fc = emseq_sam.read_tsv_pairs(args.filter_counts)
    g.check("filter_scan_primary_equals_aligned_primary", int(fc["primary_records"]), al["primary"])
    g.check("filter_pass2_processed_equals_aligned_total", int(fc["pass2_records_processed"]), al["in total"])
    mapped = int(fc["mapped_primary"])
    g.check("filter_mapped_primary_have_as", int(fc["mapped_primary_missing_as"]), 0, "of %d mapped primary records" % mapped)
    g.check("filter_mapped_primary_have_xs", int(fc["mapped_primary_missing_xs"]), 0, "of %d mapped primary records" % mapped)
    g.info("filter_mapped_primary_missing_yd", int(fc["mapped_primary_missing_yd"]), "of %d mapped primary records" % mapped)
    for key, value in fc.items():
        if key.startswith("check_"):
            g.check("filter_" + key, value.split(" ")[0], "PASS", value)
    removed_primary = int(fc["removed_primary_records"])
    rejected = int(fc["pass2_records_filter_rejected"])
    g.check("final_primary_equals_aligned_minus_removed", fi["primary"], al["primary"] - removed_primary)
    g.check("final_total_equals_aligned_minus_rejected", fi["in total"], al["in total"] - rejected)
    for row in read_cram_check(args.cram_check):
        g.check("cram_%s" % row["label"], row["status"], "PASS", row.get("first_problem", ""))
    calls = read_contig_calls(args.contig_calls)
    skip = {c for c in args.calls_skip.split(",") if c}
    idx = {n: m for n, _l, m, _u in emseq_sam.idxstats_file(args.final_idxstats)}
    for name, role in read_contigs(args.contigs):
        if role in CALL_ROLES and name not in skip and idx.get(name, 0) > 0:
            g.check("calls_CpG_on_%s" % name, calls.get((name, "CpG"), 0) > 0, True, "%d mapped records" % idx[name])
    for ctx in ("CpG", "CHG", "CHH"):
        total = sum(v for (c, x), v in calls.items() if x == ctx)
        g.check("calls_%s_total_above_zero" % ctx, total > 0, True, "%d calls" % total)
    unknown = sorted({c for c, _x in calls} - {n for n, _r in read_contigs(args.contigs)})
    g.check("calls_only_on_reference_contigs", ",".join(unknown), "")
    return g


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--tg-r1-json")
    parser.add_argument("--tg-r2-json")
    parser.add_argument("--clip-r2", type=int, required=True)
    parser.add_argument("--three-prime-clip-r1", type=int, required=True)
    parser.add_argument("--aligned-flagstat", required=True)
    parser.add_argument("--final-flagstat", required=True)
    parser.add_argument("--final-idxstats", required=True)
    parser.add_argument("--filter-counts", required=True)
    parser.add_argument("--cram-check", required=True)
    parser.add_argument("--contig-calls", required=True)
    parser.add_argument("--contigs", required=True)
    parser.add_argument("--calls-skip", default="")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    try:
        g = run_gates(args)
    except (emseq_sam.PipelineCheckError, KeyError, ValueError) as exc:
        emseq_sam.stop("cannot evaluate the gates: %s" % exc)
    with open(args.out, "w") as fh:
        fh.write("check\tstatus\tobserved\texpected\tnote\n")
        fh.write("sample\tINFO\t%s\t\t\n" % args.sample)
        for name, status, obs, exp, note in g.rows:
            fh.write("%s\t%s\t%s\t%s\t%s\n" % (name, status, obs, "" if exp is None and status == "INFO" else exp, note))
    bad = g.failed()
    if bad:
        emseq_sam.stop("; ".join("%s observed %s expected %s" % (r[0], r[2], r[3]) for r in bad))


if __name__ == "__main__":
    main()
