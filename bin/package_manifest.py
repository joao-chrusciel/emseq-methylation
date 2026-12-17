#!/usr/bin/env python3
"""Check the package file set of one sample and write its manifest files.

Inputs are every file the pipeline publishes into the package folder, the
per-process versions files and the calls fingerprint of MethylDackel. The set
of package file names must equal exactly the set expected for the run mode
(aligner, duplicate marking, removed-fragment CRAM, FastQC). Outputs:

<P>.versions.tsv     process, tool, version for every tool that ran
<P>.fingerprint.tsv  content identity independent of compression: SHA-256 and
                     line count of each uncompressed bedGraph, canonical
                     SHA-256 and record count of each CRAM, record counts
<P>.contents.tsv     name, bytes, sha256, kind of every package file,
                     including the two files above but not itself

See docs/pipeline_notes.md#package.
"""

import argparse
import os
import platform

import emseq_sam

CONTEXTS = ("CpG", "CHG", "CHH")


def expected_files(prefix, aligner, markdup, keep_removed, fastqc):
    """Return the package file names that the pipeline publishes, before the manifest files."""
    p = prefix
    names = [
        p + ".trim_galore.log",
        p + ".R1.trimming_report.txt",
        p + ".R1.trimming_report.json",
        p + ".R2.trimming_report.txt",
        p + ".R2.trimming_report.json",
    ]
    if fastqc:
        names += [p + ".R1_fastqc.html", p + ".R1_fastqc.zip", p + ".R2_fastqc.html", p + ".R2_fastqc.zip"]
    names.append(p + (".parabricks.log" if aligner == "parabricks" else ".bwameth.log"))
    if markdup in ("parabricks", "both"):
        names.append(p + ".pb_duplicate_metrics.txt")
    names += [p + ".filter_counts.tsv", p + ".filter_pass2.json", p + ".drop_reasons.tsv.gz"]
    if markdup in ("picard", "both"):
        names += [p + ".markdup_metrics.txt", p + ".markdup.log"]
    if markdup == "both":
        names.append(p + ".dup_compare.tsv")
    names += [p + ".%s.bedGraph.gz" % c for c in CONTEXTS]
    names.append(p + ".methyldackel.log")
    for c in CONTEXTS:
        names += [p + ".mbias_%s.txt" % c, p + ".mbias_%s.log" % c, p + ".mbias_%s_OT.svg" % c, p + ".mbias_%s_OB.svg" % c]
    names += [p + ".cram", p + ".cram.crai", p + ".cram_format.txt"]
    if keep_removed:
        names += [p + ".removed.cram", p + ".removed.cram.crai"]
    names += [
        p + ".cram_check.tsv",
        p + ".aligned.flagstat.txt",
        p + ".flagstat.txt",
        p + ".stats.txt",
        p + ".idxstats.tsv",
        p + ".spikein.tsv",
        p + ".contig_calls.tsv",
        p + ".qc_summary.tsv",
    ]
    return names


def kind_of(prefix, name):
    """Return the kind label of a package file."""
    rest = name[len(prefix) + 1:] if name.startswith(prefix + ".") else name
    if rest.endswith(".bedGraph.gz"):
        return "calls"
    if rest.startswith("removed.cram"):
        return "removed_alignments"
    if rest.startswith("cram"):
        return "alignments" if rest in ("cram", "cram.crai", "cram_format.txt") else "check"
    if rest.startswith("R1") or rest.startswith("R2") or rest.startswith("trim_galore"):
        return "trim_qc"
    if rest in ("parabricks.log", "bwameth.log"):
        return "aligner_log"
    if rest.startswith("filter_") or rest.startswith("drop_reasons"):
        return "filter_qc"
    if rest.startswith("markdup") or rest.startswith("pb_duplicate") or rest.startswith("dup_compare"):
        return "duplicates"
    if rest.startswith("mbias") or rest == "methyldackel.log":
        return "mbias_and_calls_log"
    if rest in ("aligned.flagstat.txt",):
        return "prefilter_qc"
    if rest in ("flagstat.txt", "stats.txt", "idxstats.tsv"):
        return "final_bam_qc"
    if rest in ("spikein.tsv", "contig_calls.tsv", "qc_summary.tsv"):
        return "check"
    if rest in ("versions.tsv", "fingerprint.tsv"):
        return "provenance"
    return "other"


def merge_versions(paths):
    """Return sorted unique (process, tool, version) rows from the versions files."""
    rows = set()
    for path in paths:
        with open(path) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) != 3 or not all(parts):
                    raise emseq_sam.PipelineCheckError("bad versions line in %s: %r" % (path, line))
                rows.add(tuple(parts))
    rows.add(("PACKAGE_MANIFEST", "python", platform.python_version()))
    return sorted(rows)


def fingerprint_rows(prefix, by_name, calls_fingerprint, stub):
    """Return (metric, value) rows that identify the package content independently of compression."""
    rows = []
    if stub:
        return [("stub", "1")]
    with open(calls_fingerprint) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rec = dict(zip(header, line.rstrip("\n").split("\t")))
            rows.append(("%s_uncompressed_sha256" % rec["context"], rec["uncompressed_sha256"]))
            rows.append(("%s_uncompressed_lines" % rec["context"], rec["uncompressed_lines"]))
    with open(by_name[prefix + ".cram_check.tsv"]) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            rec = dict(zip(header, line.rstrip("\n").split("\t")))
            rows.append(("cram_%s_records" % rec["label"], rec["cram_records"]))
            rows.append(("cram_%s_canonical_sha256" % rec["label"], rec["cram_canonical_sha256"]))
    fc = emseq_sam.read_tsv_pairs(by_name[prefix + ".filter_counts.tsv"])
    for key in ("primary_records", "fragments", "dropped_fragments", "removed_primary_records"):
        rows.append(("filter_" + key, fc[key]))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--aligner", required=True, choices=("parabricks", "bwameth"))
    parser.add_argument("--markdup", required=True, choices=("picard", "parabricks", "both"))
    parser.add_argument("--keep-removed", required=True, choices=("true", "false"))
    parser.add_argument("--fastqc", required=True, choices=("true", "false"))
    parser.add_argument("--calls-fingerprint", required=True)
    parser.add_argument("--versions", nargs="+", required=True)
    parser.add_argument("--files", nargs="+", required=True)
    parser.add_argument("--stub", action="store_true")
    parser.add_argument("--out-dir", default=".")
    args = parser.parse_args(argv)
    p = args.prefix
    by_name = {}
    for path in args.files:
        name = os.path.basename(path)
        if name in by_name:
            emseq_sam.stop("package file name %s given twice" % name)
        by_name[name] = path
    expected = expected_files(p, args.aligner, args.markdup, args.keep_removed == "true", args.fastqc == "true")
    missing = sorted(set(expected) - set(by_name))
    extra = sorted(set(by_name) - set(expected))
    if missing or extra:
        emseq_sam.stop("package file set differs from the expected set: missing %s; unexpected %s" % (missing or "none", extra or "none"))
    try:
        versions = merge_versions(args.versions)
        fp = fingerprint_rows(p, by_name, args.calls_fingerprint, args.stub)
    except (emseq_sam.PipelineCheckError, KeyError, OSError) as exc:
        emseq_sam.stop(str(exc))
    v_path = os.path.join(args.out_dir, p + ".versions.tsv")
    f_path = os.path.join(args.out_dir, p + ".fingerprint.tsv")
    c_path = os.path.join(args.out_dir, p + ".contents.tsv")
    with open(v_path, "w") as fh:
        fh.write("process\ttool\tversion\n")
        for row in versions:
            fh.write("\t".join(row) + "\n")
    with open(f_path, "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in fp:
            fh.write("%s\t%s\n" % (key, value))
    entries = dict(by_name)
    entries[os.path.basename(v_path)] = v_path
    entries[os.path.basename(f_path)] = f_path
    with open(c_path, "w") as fh:
        fh.write("name\tbytes\tsha256\tkind\n")
        for name in sorted(entries):
            path = entries[name]
            fh.write("%s\t%d\t%s\t%s\n" % (name, os.path.getsize(path), emseq_sam.sha256_file(path), kind_of(p, name)))


if __name__ == "__main__":
    main()
