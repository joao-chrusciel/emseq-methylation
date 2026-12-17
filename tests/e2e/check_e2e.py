#!/usr/bin/env python3
"""Assertions of the CPU end-to-end test on the toy data.

Each check writes one row (check, status, detail) to --out; the script exits
non-zero when any check fails. The checks:

package       the folder holds exactly contents.tsv plus the files it lists,
              with the listed bytes and SHA-256
gates         qc_summary.tsv and cram_check.tsv have no failure
fingerprint   the uncompressed SHA-256 and line count recorded for each
              bedGraph equal those of the decompressed package file
dark          every planted dark fragment present in the alignments was
              removed by the dark rule, and the dark rule removed nothing else
xs            every fragment removed by the XS rule is a planted decoy
              chimera, and at least one was removed
removed       the removed CRAM holds exactly the removed read names, and the
              main CRAM none of them
beta          CpG methylation in the methylated lambda region is within
              --beta-tolerance of the simulated value, pUC19 CpG is above
              0.95, and CH methylation is below 0.01
mbias         each context table has OT and OB rows for read 1 and read 2
versions      every tool of the run's path is listed (--aligner, --markdup),
              and in markdup both the duplicate comparison was written
trim          both trimming reports record clip_r2 15 and
              three_prime_clip_r1 10, and pairs were removed (short inserts)
"""

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys

CONTEXTS = ("CpG", "CHG", "CHH")


class Checks:
    def __init__(self):
        self.rows = []

    def add(self, name, ok, detail=""):
        self.rows.append((name, "PASS" if ok else "FAIL", str(detail)))

    def failed(self):
        return [r for r in self.rows if r[1] != "PASS"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]


def pairs(path):
    return {r["metric"]: r["value"] for r in read_tsv(path)}


def cram_names(samtools, cram, ref):
    out = subprocess.run([samtools, "view", "-T", ref, cram], check=True, stdout=subprocess.PIPE).stdout
    return {line.split(b"\t", 1)[0].decode() for line in out.splitlines() if line}


def bedgraph_sums(path, contig=None, lo=None, hi=None):
    m = u = 0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("track"):
                continue
            f = line.rstrip("\n").split("\t")
            if contig is not None and f[0] != contig:
                continue
            pos = int(f[1])
            if lo is not None and not (lo <= pos < hi):
                continue
            m += int(f[4])
            u += int(f[5])
    return m, u


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--package", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--truth", required=True)
    parser.add_argument("--ref", required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--region-start", type=int, default=10010)
    parser.add_argument("--region-end", type=int, default=19990)
    parser.add_argument("--expected-beta", type=float, default=0.8)
    parser.add_argument("--beta-tolerance", type=float, default=0.05)
    parser.add_argument("--clip-r2", type=int, default=15)
    parser.add_argument("--three-prime-clip-r1", type=int, default=10)
    parser.add_argument("--aligner", choices=("bwameth", "parabricks"), default="bwameth")
    parser.add_argument("--markdup", choices=("picard", "parabricks", "both"), default="picard")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    c = Checks()
    pkg = args.package
    p = args.prefix

    def f(name):
        return os.path.join(pkg, p + "." + name)

    contents = read_tsv(f("contents.tsv"))
    listed = {r["name"]: r for r in contents}
    present = set(os.listdir(pkg))
    c.add("package_file_set", present == set(listed) | {p + ".contents.tsv"}, "missing %s extra %s" % (sorted(set(listed) - present), sorted(present - set(listed) - {p + ".contents.tsv"})))
    bad = [n for n, r in listed.items() if n in present and (int(r["bytes"]) != os.path.getsize(os.path.join(pkg, n)) or r["sha256"] != sha256(os.path.join(pkg, n)))]
    c.add("package_bytes_and_sha256", not bad, bad)

    qc = read_tsv(f("qc_summary.tsv"))
    c.add("qc_summary_no_failure", qc and all(r["status"] in ("PASS", "INFO") for r in qc), [r["check"] for r in qc if r["status"] == "FAIL"])
    cram = read_tsv(f("cram_check.tsv"))
    c.add("cram_check_pass", len(cram) == 2 and all(r["status"] == "PASS" for r in cram), [(r["label"], r["status"], r["first_problem"]) for r in cram])

    fp = pairs(f("fingerprint.tsv"))
    for ctx in CONTEXTS:
        h = hashlib.sha256()
        n = 0
        with gzip.open(f("%s.bedGraph.gz" % ctx), "rb") as fh:
            for line in fh:
                h.update(line)
                n += 1
        c.add("fingerprint_%s" % ctx, fp.get("%s_uncompressed_sha256" % ctx) == h.hexdigest() and fp.get("%s_uncompressed_lines" % ctx) == str(n), "lines %d" % n)

    truth = {r["qname"]: r["kind"] for r in read_tsv(args.truth)}
    with gzip.open(f("drop_reasons.tsv.gz"), "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        reasons = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]
    dark = {r["qname"] for r in reasons if r["dark_fraction"] == "1" or r["dark_run"] == "1"}
    xs = {r["qname"] for r in reasons if r["xs_r1"] == "1" or r["xs_r2"] == "1"}
    dropped = {r["qname"] for r in reasons}
    main_names = cram_names(args.samtools, f("cram"), args.ref)
    removed_names = cram_names(args.samtools, f("removed.cram"), args.ref)
    aligned_names = main_names | removed_names
    planted_dark = {q for q, k in truth.items() if k in ("dark_all_g", "dark_run") and q in aligned_names}
    c.add("dark_planted_all_removed", planted_dark and planted_dark <= dark, "%d planted in the alignments, %d not removed" % (len(planted_dark), len(planted_dark - dark)))
    c.add("dark_rule_removed_only_planted", dark <= planted_dark, sorted(dark - planted_dark)[:10])
    planted_chimera = {q for q, k in truth.items() if k == "decoy_chimera"}
    c.add("xs_rule_removed_only_planted_chimeras", xs <= planted_chimera, sorted(xs - planted_chimera)[:10])
    c.add("xs_rule_removed_some_chimeras", len(xs) > 0, "%d of %d planted chimeras removed" % (len(xs & planted_chimera), len(planted_chimera)))
    c.add("removed_cram_holds_the_removed_names", removed_names == dropped, "removed CRAM %d names, drop list %d" % (len(removed_names), len(dropped)))
    c.add("main_cram_holds_no_removed_name", not (main_names & dropped), len(main_names & dropped))
    short = {q for q, k in truth.items() if k == "short_insert"}
    c.add("short_inserts_removed_by_trimming", not (short & aligned_names), len(short & aligned_names))

    m, u = bedgraph_sums(f("CpG.bedGraph.gz"), "phage_lambda", args.region_start, args.region_end)
    beta = m / (m + u) if m + u else -1
    c.add("beta_methylated_region", abs(beta - args.expected_beta) <= args.beta_tolerance, "%.4f from %d calls" % (beta, m + u))
    m, u = bedgraph_sums(f("CpG.bedGraph.gz"), "plasmid_puc19c")
    beta = m / (m + u) if m + u else -1
    c.add("beta_puc19_cpg", beta >= 0.95, "%.4f from %d calls" % (beta, m + u))
    m1, u1 = bedgraph_sums(f("CHG.bedGraph.gz"))
    m2, u2 = bedgraph_sums(f("CHH.bedGraph.gz"))
    beta = (m1 + m2) / (m1 + u1 + m2 + u2) if m1 + u1 + m2 + u2 else -1
    c.add("beta_ch", 0 <= beta < 0.01, "%.5f from %d calls" % (beta, m1 + u1 + m2 + u2))

    for ctx in CONTEXTS:
        rows = set()
        with open(f("mbias_%s.txt" % ctx)) as fh:
            for line in fh:
                parts = line.split("\t")
                if len(parts) > 2:
                    rows.add((parts[0], parts[1]))
        c.add("mbias_%s_rows" % ctx, {("OT", "1"), ("OT", "2"), ("OB", "1"), ("OB", "2")} <= rows, sorted(rows))

    tools = {r["tool"] for r in read_tsv(f("versions.tsv"))}
    need = {"trim_galore", "samtools", "MethylDackel", "python"}
    need |= {"bwameth", "bwa"} if args.aligner == "bwameth" else {"pbrun"}
    if args.markdup in ("picard", "both"):
        need.add("picard")
    if args.markdup == "both":
        dc = pairs(f("dup_compare.tsv"))
        c.add("dup_compare_written", dc.get("agreement_all_primary", "NA") != "NA", {k: dc.get(k) for k in ("both", "pb_only", "picard_only", "agreement_all_primary", "jaccard_flagged_by_either")})
    c.add("versions_cover_every_tool", need <= tools and all(r["version"] not in ("", "stub") for r in read_tsv(f("versions.tsv"))), sorted(need - tools))

    pv = None
    for read in ("R1", "R2"):
        with open(f("%s.trimming_report.json" % read)) as fh:
            rep = json.load(fh)
        par = rep["parameters"]
        c.add("trim_%s_clips" % read, par.get("clip_r2") == args.clip_r2 and par.get("three_prime_clip_r1") == args.three_prime_clip_r1, (par.get("clip_r2"), par.get("three_prime_clip_r1")))
        pv = rep["pair_validation"]
    c.add("trim_removed_pairs", pv and pv.get("pairs_removed", 0) > 0, pv)

    fc = pairs(f("filter_counts.tsv"))
    c.add("filter_counts_consistent", fc.get("dropped_fragments") == str(len(dropped)) and fc.get("candidate_fragments") == str(len(dropped)), {k: fc.get(k) for k in ("candidate_fragments", "dropped_fragments", "dropped_xs_only", "dropped_dark_only", "dropped_both")})

    with open(args.out, "w") as fh:
        fh.write("check\tstatus\tdetail\n")
        for row in c.rows:
            fh.write("\t".join(row) + "\n")
    for row in c.rows:
        sys.stdout.write("%-45s %s  %s\n" % row)
    if c.failed():
        sys.stderr.write("STOP %d end-to-end checks failed\n" % len(c.failed()))
        sys.exit(1)


if __name__ == "__main__":
    main()
