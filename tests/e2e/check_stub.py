#!/usr/bin/env python3
"""Assertions of the GPU-path stub test (nextflow run -stub, no GPU).

package   the package folder holds exactly the files expected for aligner
          parabricks and the given markdup mode, plus the manifest files
gpu task  the Parabricks task ran with apptainer --nv, saw the
          CUDA_VISIBLE_DEVICES value exported by the test, passed a read
          group with PU, passed --low-memory (pb_low_memory defaults to
          true), and pbrun's dry run accepted the production argument
          set and reported the -U override
markdup   modes parabricks and both pass --out-duplicate-metrics and the
          optical distance and no --no-markdups; mode picard passes
          --no-markdups and neither of the others; only the Picard modes
          ran Picard and its index, only mode both ran the duplicate
          comparison, and every mode ran the filter, the calls, the CRAM
          and the manifest once
"""

import argparse
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src", "bin"))

import package_manifest as pm


def task_dirs(work_dir, needle):
    out = []
    for sh in glob.glob(os.path.join(work_dir, "*", "*", ".command.sh")):
        with open(sh) as fh:
            if needle in fh.read():
                out.append(os.path.dirname(sh))
    return out


def process_dirs(work_dir, process):
    """Task folders whose .command.run header names the process."""
    out = []
    for run in glob.glob(os.path.join(work_dir, "*", "*", ".command.run")):
        with open(run) as fh:
            if ("## name: '%s (" % process) in fh.read(4096):
                out.append(os.path.dirname(run))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--markdup", choices=("both", "parabricks", "picard"), default="both")
    parser.add_argument("--cuda-value", default="stub-check")
    args = parser.parse_args(argv)
    rows = []

    def add(name, ok, detail=""):
        rows.append((name, "PASS" if ok else "FAIL", str(detail)))

    pkg = os.path.join(args.outdir, "package")
    present = set(os.listdir(pkg))
    expected = set(pm.expected_files(args.prefix, "parabricks", args.markdup, True, False))
    expected |= {args.prefix + ".versions.tsv", args.prefix + ".fingerprint.tsv", args.prefix + ".contents.tsv"}
    add("package_file_set_parabricks_" + args.markdup, present == expected, "missing %s extra %s" % (sorted(expected - present), sorted(present - expected)))
    tasks = task_dirs(args.work_dir, "pbrun fq2bam_meth")
    add("one_parabricks_task", len(tasks) == 1, tasks)
    if len(tasks) == 1:
        t = tasks[0]
        run = open(os.path.join(t, ".command.run")).read()
        sh = open(os.path.join(t, ".command.sh")).read()
        add("apptainer_nv", " --nv " in run, "")
        add("cuda_visible_devices_whitelisted", open(os.path.join(t, "cuda_env.txt")).read().strip() == args.cuda_value, open(os.path.join(t, "cuda_env.txt")).read().strip())
        add("read_group_has_pu", "\\tPU:%s'" % args.sample in sh, "")
        add("dry_run_flag", "--dry-run" in sh, "")
        log = open(os.path.join(t, args.prefix + ".parabricks.log")).read()
        add("dry_run_passed", "All dry run checks passed" in log, "")
        add("unpaired_override_reported", "overriding default value for `-U`" in log, "")
        add("bwa_options", "--bwa-options '-U 17 -K 10000000'" in sh, "")
        add("low_memory", "--low-memory" in sh, "")
        if args.markdup == "picard":
            add("picard_mode_passes_no_markdups", "--no-markdups" in sh and "--out-duplicate-metrics" not in sh and "--optical-duplicate-pixel-distance" not in sh, "")
        else:
            add(args.markdup + "_mode_marks_in_parabricks", "--no-markdups" not in sh and "--out-duplicate-metrics" in sh and "--optical-duplicate-pixel-distance 2500" in sh, "")
    picard = process_dirs(args.work_dir, "PICARD_MARKDUPLICATES")
    add("picard_tasks", len(picard) == (0 if args.markdup == "parabricks" else 1), len(picard))
    index = process_dirs(args.work_dir, "SAMTOOLS_INDEX")
    add("samtools_index_tasks", len(index) == len(picard), len(index))
    dupc = process_dirs(args.work_dir, "DUP_COMPARE")
    add("dup_compare_tasks", len(dupc) == (1 if args.markdup == "both" else 0), len(dupc))
    for proc in ("FRAGMENT_FILTER", "METHYLDACKEL_EXTRACT", "SAMTOOLS_CRAM", "PACKAGE_MANIFEST"):
        add("one_%s_task" % proc.lower(), len(process_dirs(args.work_dir, proc)) == 1, "")
    for row in rows:
        sys.stdout.write("%-45s %s  %s\n" % row)
    if any(r[1] != "PASS" for r in rows):
        sys.stderr.write("STOP stub checks failed\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
