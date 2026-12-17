#!/usr/bin/env python3
"""GPU x CPU comparison for the short validation test.

Subcommands:

fastq-sync  checks that two FASTQ files (gzip) hold the same read names in
            the same order, comparing the first word of each header with a
            trailing /1 or /2 removed.

merge       compares the primary records of three BAMs of the same trimmed
            pairs: the GPU run (Parabricks, -U 17), the CPU run (bwa-meth,
            -U 17) and the CPU control (bwa-meth, -U 100). All three must be
            sorted by read name with samtools sort -N (ASCII order). For each
            read name, read 1 is compared with read 1 and read 2 with read 2.

            GPU against CPU: contig, position and strand (same position),
            CIGAR, MAPQ, the flag bits 0x2, 0x8, 0x10 and 0x200, and, when
            both records are mapped, the values of AS, XS and YD. The
            fragment filter's decision (bin/fragment_filter.py Rules) is
            taken on each aligner's records and compared per read name.
            Unmapped records count as the same position when both are
            unmapped.

            The -U check: the records whose position or 0x2 bit differs
            between the CPU -U 17 and the CPU -U 100 runs are the ones that
            -U decides. Among them, the share where the GPU record agrees
            with -U 17 (same position and 0x2) is the evidence that the GPU
            run applied -U 17.

            It also reports AS, XS and YD presence among the mapped primary
            records of each BAM, pairing statistics (properly paired, mate
            on another contig, singletons, both unmapped) of each BAM, the
            -U and -K lines of the aligner logs, and an orientation check of
            SEQ against the trimmed R2 FASTQ (for a mapped record, SEQ
            reverse-complemented when 0x10 is set must equal the read; an
            unmapped record may carry 0x10 copied from its mate with SEQ
            left as read, so either orientation is accepted and such records
            are counted).

The verdict is FAIL when the same-position share is below --min-same-position,
the read-name sets differ, a checked SEQ does not match, a mapped primary
record of the GPU or CPU run lacks AS or XS, or the -U check is below
--min-u17-agreement (or has no record to judge). Without
--min-u17-agreement, which is João's decision, the -U check is OPEN and so is
the verdict when nothing else failed. Exit 0 for PASS, 1 for FAIL, 3 for OPEN.
See docs/pipeline_notes.md#short-test.
"""

import argparse
import gzip
import sys

import emseq_sam
import fragment_filter

COMP = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
FLAG_BITS = (0x2, 0x8, 0x10, 0x200)
TAGS = (b"AS", b"XS", b"YD")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def read_name(header):
    name = header[1:].split()[0]
    if name.endswith(b"/1") or name.endswith(b"/2"):
        name = name[:-2]
    return name


def fastq_records(path):
    """Yield (name, seq) from a gzip FASTQ file."""
    with gzip.open(path, "rb") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s = fh.readline().rstrip(b"\n")
            plus = fh.readline()
            q = fh.readline()
            if not h.startswith(b"@") or not plus.startswith(b"+") or not q:
                raise emseq_sam.PipelineCheckError("%s is not a well-formed FASTQ near read %r" % (path, h[:80]))
            yield read_name(h.rstrip(b"\n")), s


def cmd_fastq_sync(args):
    n = 0
    a = fastq_records(args.r1)
    b = fastq_records(args.r2)
    while True:
        ra = next(a, None)
        rb = next(b, None)
        if ra is None and rb is None:
            break
        if ra is None or rb is None or ra[0] != rb[0]:
            emseq_sam.stop("read names differ at record %d: %r vs %r" % (n + 1, ra and ra[0], rb and rb[0]))
        n += 1
    sys.stdout.write("fastq_sync\tPASS\t%d records\n" % n)


def tag_values(f):
    """Return {tag: value} for AS, XS and YD of a record split with maxsplit 11."""
    out = {}
    if len(f) > 11:
        for t in f[11].split(b"\t"):
            if t[:2] in TAGS and t[2:3] == b":" and t[4:5] == b":":
                out[t[:2]] = t[5:]
    return out


def group_by_name(lines):
    """Yield (name, {1: fields, 2: fields}) from name-sorted primary SAM lines."""
    current = None
    group = {}
    for line in lines:
        f = line.split(b"\t", 11)
        name = f[0]
        flag = int(f[1])
        if flag & 0x900:
            continue
        read = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
        if read == 0:
            raise emseq_sam.PipelineCheckError("record %s is neither read 1 nor read 2" % name.decode())
        if name != current:
            if current is not None:
                yield current, group
            if current is not None and name < current:
                raise emseq_sam.PipelineCheckError("BAM is not sorted by read name in ASCII order (samtools sort -N) at %s" % name.decode())
            current = name
            group = {}
        if read in group:
            raise emseq_sam.PipelineCheckError("read name %s has two primary read %d records" % (name.decode(), read))
        group[read] = f
    if current is not None:
        yield current, group


def merge_groups(*streams):
    """Yield (name, [group or None for each stream]) over name-sorted record streams."""
    iters = [group_by_name(s) for s in streams]
    heads = [next(it, None) for it in iters]
    while any(h is not None for h in heads):
        name = min(h[0] for h in heads if h is not None)
        groups = []
        for i, h in enumerate(heads):
            if h is not None and h[0] == name:
                groups.append(h[1])
                heads[i] = next(iters[i], None)
            else:
                groups.append(None)
        yield name, groups


class PairStats:
    def __init__(self):
        self.records = 0
        self.mapped = 0
        self.with_as = 0
        self.with_xs = 0
        self.with_yd = 0
        self.r1 = 0
        self.proper = 0
        self.mate_other_contig = 0
        self.singletons = 0
        self.both_unmapped = 0

    def add(self, f):
        flag = int(f[1])
        self.records += 1
        if not flag & 0x4:
            self.mapped += 1
            tags = tag_values(f)
            if b"AS" in tags:
                self.with_as += 1
            if b"XS" in tags:
                self.with_xs += 1
            if b"YD" in tags:
                self.with_yd += 1
        if flag & 0x40:
            self.r1 += 1
            if flag & 0x2:
                self.proper += 1
            if not flag & 0x4 and not flag & 0x8 and f[6] not in (b"=", f[2]):
                self.mate_other_contig += 1
            if bool(flag & 0x4) != bool(flag & 0x8):
                self.singletons += 1
            if flag & 0x4 and flag & 0x8:
                self.both_unmapped += 1

    def tags_complete(self):
        """True when every mapped primary record carries AS and XS."""
        return self.with_as == self.mapped and self.with_xs == self.mapped

    def rows(self, label):
        def share(a, b):
            return "%.6f" % (a / b) if b else "NA"

        return [
            (label + "_primary_records", self.records),
            (label + "_mapped_primary", self.mapped),
            (label + "_mapped_primary_missing_as", self.mapped - self.with_as),
            (label + "_mapped_primary_missing_xs", self.mapped - self.with_xs),
            (label + "_mapped_primary_missing_yd", self.mapped - self.with_yd),
            (label + "_as_present_share_of_mapped", share(self.with_as, self.mapped)),
            (label + "_xs_present_share_of_mapped", share(self.with_xs, self.mapped)),
            (label + "_yd_present_share_of_mapped", share(self.with_yd, self.mapped)),
            (label + "_pairs", self.r1),
            (label + "_properly_paired_share", share(self.proper, self.r1)),
            (label + "_mate_on_other_contig_share", share(self.mate_other_contig, self.r1)),
            (label + "_singleton_pairs_share", share(self.singletons, self.r1)),
            (label + "_both_unmapped_pairs_share", share(self.both_unmapped, self.r1)),
        ]


def same_position(fa, fb):
    flag_a = int(fa[1])
    flag_b = int(fb[1])
    if flag_a & 0x4 and flag_b & 0x4:
        return True
    if flag_a & 0x4 or flag_b & 0x4:
        return False
    return fa[2] == fb[2] and fa[3] == fb[3] and (flag_a & 0x10) == (flag_b & 0x10)


def same_place_and_pairing(fa, fb):
    return same_position(fa, fb) and (int(fa[1]) & 0x2) == (int(fb[1]) & 0x2)


def drops(group, rules):
    """True when the fragment filter would remove this read name, judged on its primary records."""
    for f in group.values():
        tags = tag_values(f)
        as_score = int(tags[b"AS"]) if b"AS" in tags else None
        xs_score = int(tags[b"XS"]) if b"XS" in tags else None
        if rules.bits(int(f[1]), f[9], as_score, xs_score):
            return True
    return False


def compare(gpu_lines, cpu_lines, orient_r2, gpu_stats, cpu_stats, u100_lines=None, u100_stats=None, rules=None):
    """Return the comparison counters for name-sorted record streams (GPU, CPU and optionally CPU -U 100)."""
    c = {
        "names_both": 0,
        "names_gpu_only": 0,
        "names_cpu_only": 0,
        "names_missing_a_mate": 0,
        "names_u100_differ": 0,
        "records_compared": 0,
        "same_position": 0,
        "same_cigar": 0,
        "same_mapq": 0,
        "records_both_mapped": 0,
        "same_as": 0,
        "same_xs": 0,
        "same_yd": 0,
        "u_sensitive_records": 0,
        "u_sensitive_gpu_as_u17": 0,
        "u_sensitive_gpu_as_u100": 0,
        "u_sensitive_gpu_as_neither": 0,
        "filter_drop_both": 0,
        "filter_drop_gpu_only": 0,
        "filter_drop_cpu_only": 0,
        "filter_keep_both": 0,
        "orientation_checked_gpu": 0,
        "orientation_mismatch_gpu": 0,
        "orientation_checked_cpu": 0,
        "orientation_mismatch_cpu": 0,
        "unmapped_reverse_flag_seq_as_read_gpu": 0,
        "unmapped_reverse_flag_seq_as_read_cpu": 0,
    }
    for bit in FLAG_BITS:
        c["same_flag_0x%x" % bit] = 0
    streams = [gpu_lines, cpu_lines] + ([u100_lines] if u100_lines is not None else [])
    for name, groups in merge_groups(*streams):
        g, k = groups[0], groups[1]
        u = groups[2] if len(groups) > 2 else None
        for group, stats in ((g, gpu_stats), (k, cpu_stats), (u, u100_stats)):
            if group is not None and stats is not None:
                for f in group.values():
                    stats.add(f)
        if u100_lines is not None and (u is None) != (k is None):
            c["names_u100_differ"] += 1
        if g is None and k is None:
            continue
        if k is None:
            c["names_gpu_only"] += 1
            continue
        if g is None:
            c["names_cpu_only"] += 1
            continue
        c["names_both"] += 1
        if set(g) != {1, 2} or set(k) != {1, 2} or (u is not None and set(u) != {1, 2}):
            c["names_missing_a_mate"] += 1
        if rules is not None:
            dg, dk = drops(g, rules), drops(k, rules)
            key = "filter_drop_both" if dg and dk else "filter_drop_gpu_only" if dg else "filter_drop_cpu_only" if dk else "filter_keep_both"
            c[key] += 1
        for read in (1, 2):
            fa = g.get(read)
            fb = k.get(read)
            if fa is None or fb is None:
                continue
            c["records_compared"] += 1
            if same_position(fa, fb):
                c["same_position"] += 1
            if fa[5] == fb[5]:
                c["same_cigar"] += 1
            if fa[4] == fb[4]:
                c["same_mapq"] += 1
            for bit in FLAG_BITS:
                if (int(fa[1]) & bit) == (int(fb[1]) & bit):
                    c["same_flag_0x%x" % bit] += 1
            if not int(fa[1]) & 0x4 and not int(fb[1]) & 0x4:
                c["records_both_mapped"] += 1
                ta, tb = tag_values(fa), tag_values(fb)
                for t, key in ((b"AS", "same_as"), (b"XS", "same_xs"), (b"YD", "same_yd")):
                    if t in ta and ta.get(t) == tb.get(t):
                        c[key] += 1
            fu = u.get(read) if u is not None else None
            if fu is not None and not same_place_and_pairing(fb, fu):
                c["u_sensitive_records"] += 1
                if same_place_and_pairing(fa, fb):
                    c["u_sensitive_gpu_as_u17"] += 1
                elif same_place_and_pairing(fa, fu):
                    c["u_sensitive_gpu_as_u100"] += 1
                else:
                    c["u_sensitive_gpu_as_neither"] += 1
            if read == 2 and name in orient_r2:
                want = orient_r2[name]
                for label, f in (("gpu", fa), ("cpu", fb)):
                    flag = int(f[1])
                    seq = f[9]
                    c["orientation_checked_" + label] += 1
                    if flag & 0x4:
                        if flag & 0x10 and seq == want and revcomp(seq) != want:
                            c["unmapped_reverse_flag_seq_as_read_" + label] += 1
                        if want not in (seq, revcomp(seq)):
                            c["orientation_mismatch_" + label] += 1
                        continue
                    if flag & 0x10:
                        seq = revcomp(seq)
                    if seq != want:
                        c["orientation_mismatch_" + label] += 1
    return c


def log_evidence(path, needle):
    if not path:
        return "not given"
    with open(path, errors="replace") as fh:
        for line in fh:
            if needle in line:
                return line.strip()[:300]
    return "absent"


def judge(c, gpu_stats, cpu_stats, min_same_position, min_u17_agreement):
    """Return (verdict, checks) where checks is a list of (name, status, detail)."""
    n = c["records_compared"]
    share = c["same_position"] / n if n else 0.0
    checks = [
        ("check_same_position", "PASS" if n > 0 and share >= min_same_position else "FAIL", "%.6f of %d, minimum %s" % (share, n, min_same_position)),
        ("check_read_names", "PASS" if c["names_gpu_only"] == 0 and c["names_cpu_only"] == 0 and c["names_missing_a_mate"] == 0 and c["names_u100_differ"] == 0 else "FAIL",
         "gpu only %d, cpu only %d, missing a mate %d, -U 100 run differs %d" % (c["names_gpu_only"], c["names_cpu_only"], c["names_missing_a_mate"], c["names_u100_differ"])),
        ("check_orientation", "PASS" if c["orientation_mismatch_gpu"] == 0 and c["orientation_mismatch_cpu"] == 0 else "FAIL",
         "mismatches gpu %d of %d, cpu %d of %d" % (c["orientation_mismatch_gpu"], c["orientation_checked_gpu"], c["orientation_mismatch_cpu"], c["orientation_checked_cpu"])),
        ("check_as_xs_present", "PASS" if gpu_stats.tags_complete() and cpu_stats.tags_complete() else "FAIL",
         "mapped primary without AS/XS: gpu %d/%d, cpu %d/%d" % (gpu_stats.mapped - gpu_stats.with_as, gpu_stats.mapped - gpu_stats.with_xs, cpu_stats.mapped - cpu_stats.with_as, cpu_stats.mapped - cpu_stats.with_xs)),
    ]
    ns = c["u_sensitive_records"]
    if ns == 0:
        checks.append(("check_u17_applied", "FAIL", "no record changes position or 0x2 between -U 17 and -U 100, so the run gives no evidence of -U"))
    else:
        u_share = c["u_sensitive_gpu_as_u17"] / ns
        detail = "GPU agrees with -U 17 on %d of %d -U-sensitive records (%.6f); with -U 100 on %d" % (c["u_sensitive_gpu_as_u17"], ns, u_share, c["u_sensitive_gpu_as_u100"])
        if min_u17_agreement is None:
            checks.append(("check_u17_applied", "OPEN", detail + "; minimum not set (João's decision)"))
        else:
            checks.append(("check_u17_applied", "PASS" if u_share >= min_u17_agreement else "FAIL", detail + ", minimum %s" % min_u17_agreement))
    statuses = {s for _n, s, _d in checks}
    verdict = "FAIL" if "FAIL" in statuses else "OPEN" if "OPEN" in statuses else "PASS"
    return verdict, checks


def cmd_merge(args):
    orient = {}
    if args.trimmed_r2:
        for name, seq in fastq_records(args.trimmed_r2):
            if len(orient) >= args.orientation_records:
                break
            orient[name] = seq
    rules = fragment_filter.Rules(args.filter_xs_over_as, args.filter_dark_min_g_fraction, args.filter_dark_min_leading_g)
    gpu_stats = PairStats()
    cpu_stats = PairStats()
    u100_stats = PairStats()
    view = ["-F", "0x900"]
    sg = emseq_sam.SamStream(emseq_sam.view_args(args.samtools, args.gpu, extra=view))
    sc = emseq_sam.SamStream(emseq_sam.view_args(args.samtools, args.cpu, extra=view))
    su = emseq_sam.SamStream(emseq_sam.view_args(args.samtools, args.cpu_u100, extra=view))
    c = compare(sg, sc, orient, gpu_stats, cpu_stats, su, u100_stats, rules)
    sg.close()
    sc.close()
    su.close()
    rows = [(k, v) for k, v in c.items()]
    n = c["records_compared"]
    share = c["same_position"] / n if n else 0.0
    rows.append(("same_position_share", "%.6f" % share))
    for key in ["same_cigar", "same_mapq"] + ["same_flag_0x%x" % b for b in FLAG_BITS]:
        rows.append((key + "_share", "%.6f" % (c[key] / n) if n else "NA"))
    nm = c["records_both_mapped"]
    for key in ("same_as", "same_xs", "same_yd"):
        rows.append((key + "_share_of_both_mapped", "%.6f" % (c[key] / nm) if nm else "NA"))
    nb = c["names_both"]
    rows.append(("filter_decision_agreement_share", "%.6f" % ((c["filter_drop_both"] + c["filter_keep_both"]) / nb) if nb else "NA"))
    rows.append(("filter_thresholds", "xs_over_as %s, dark_min_g_fraction %s, dark_min_leading_g %s" % (args.filter_xs_over_as, args.filter_dark_min_g_fraction, args.filter_dark_min_leading_g)))
    rows += gpu_stats.rows("gpu") + cpu_stats.rows("cpu") + u100_stats.rows("cpu_u100")
    rows.append(("gpu_log_U_override_evidence", log_evidence(args.gpu_log, "overriding default value for `-U`")))
    rows.append(("gpu_log_U_value_evidence", log_evidence(args.gpu_log, "-U %s" % args.unpaired_penalty)))
    rows.append(("gpu_log_K_value_evidence", log_evidence(args.gpu_log, "-K %s" % args.batch_bases)))
    rows.append(("cpu_log_U_evidence", log_evidence(args.cpu_log, "-U%s" % args.unpaired_penalty)))
    rows.append(("cpu_log_K_evidence", log_evidence(args.cpu_log, "-K%s" % args.batch_bases)))
    verdict, checks = judge(c, gpu_stats, cpu_stats, args.min_same_position, args.min_u17_agreement)
    rows.append(("criterion_min_same_position", args.min_same_position))
    rows.append(("criterion_min_u17_agreement", "not set" if args.min_u17_agreement is None else args.min_u17_agreement))
    for name, status, detail in checks:
        rows.append((name, "%s (%s)" % (status, detail)))
    rows.append(("verdict", verdict))
    with open(args.out, "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in rows:
            fh.write("%s\t%s\n" % (key, value))
    sys.stdout.write("verdict\t%s\tsame_position_share %.6f\n" % (verdict, share))
    if verdict == "FAIL":
        sys.exit(1)
    if verdict == "OPEN":
        sys.exit(3)


def share_arg(text):
    v = float(text)
    if not 0 <= v <= 1:
        raise argparse.ArgumentTypeError("must be from 0 to 1")
    return v


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    fs = sub.add_parser("fastq-sync")
    fs.add_argument("--r1", required=True)
    fs.add_argument("--r2", required=True)
    fs.set_defaults(func=cmd_fastq_sync)
    mg = sub.add_parser("merge")
    mg.add_argument("--gpu", required=True, help="GPU BAM (-U 17) sorted with samtools sort -N")
    mg.add_argument("--cpu", required=True, help="CPU BAM (-U 17) sorted with samtools sort -N")
    mg.add_argument("--cpu-u100", required=True, help="CPU BAM aligned with -U 100, sorted with samtools sort -N")
    mg.add_argument("--gpu-log")
    mg.add_argument("--cpu-log")
    mg.add_argument("--unpaired-penalty", default="17")
    mg.add_argument("--batch-bases", default="10000000")
    mg.add_argument("--trimmed-r2", help="trimmed R2 FASTQ (gzip) for the orientation check")
    mg.add_argument("--orientation-records", type=int, default=100000)
    mg.add_argument("--min-same-position", type=share_arg, default=0.99)
    mg.add_argument("--min-u17-agreement", type=share_arg, help="João's minimum share of -U-sensitive records where the GPU agrees with -U 17; without it the check is OPEN")
    mg.add_argument("--filter-xs-over-as", type=int, default=0)
    mg.add_argument("--filter-dark-min-g-fraction", default="0.90")
    mg.add_argument("--filter-dark-min-leading-g", type=int, default=10)
    mg.add_argument("--samtools", default="samtools")
    mg.add_argument("--out", required=True)
    mg.set_defaults(func=cmd_merge)
    args = parser.parse_args(argv)
    try:
        args.func(args)
    except emseq_sam.PipelineCheckError as exc:
        emseq_sam.stop(str(exc))


if __name__ == "__main__":
    main()
