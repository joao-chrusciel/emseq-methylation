#!/usr/bin/env python3
"""Assertions of the GPU-path stub test (nextflow run -stub-run, no GPU).

package   the sample folder holds exactly the files expected for aligner
          parabricks and the given markdup mode, plus the manifest files
gpu task  the Parabricks task passed a read group with PU, the bwa options
          and --low-memory (pb_low_memory defaults to true); with --pbrun
          (a run inside the Parabricks image) pbrun's dry run accepted the
          argument set and reported the -U override, and with
          --engine apptainer the task ran with --nv and saw the
          CUDA_VISIBLE_DEVICES value exported by the test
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
            head = fh.read(4096)
            if ("## name: '%s (" % process) in head or (":%s (" % process) in head:
                out.append(os.path.dirname(run))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample-dir", required=True)
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--markdup", choices=("both", "parabricks", "picard"), default="both")
    parser.add_argument("--cuda-value", default="stub-check")
    parser.add_argument("--pbrun", action="store_true")
    parser.add_argument("--engine", choices=("none", "apptainer", "docker"), default="none")
    parser.add_argument("--samples", type=int, default=1)
    args = parser.parse_args(argv)
    rows = []

    def add(name, ok, detail=""):
        rows.append((name, "PASS" if ok else "FAIL", str(detail)))

    present = {f for f in os.listdir(args.sample_dir) if os.path.isfile(os.path.join(args.sample_dir, f))}
    expected = set(pm.expected_files(args.prefix, "parabricks", args.markdup, True, False))
    expected |= {args.prefix + ".versions.tsv", args.prefix + ".fingerprint.tsv", args.prefix + ".contents.tsv"}
    add("package_file_set_parabricks_" + args.markdup, present == expected, "missing %s extra %s" % (sorted(expected - present), sorted(present - expected)))
    tasks = [t for t in task_dirs(args.work_dir, "pbrun fq2bam_meth") if os.path.exists(os.path.join(t, args.prefix + ".parabricks.log"))]
    add("one_parabricks_task", len(tasks) == 1, tasks)
    if len(tasks) == 1:
        t = tasks[0]
        run = open(os.path.join(t, ".command.run")).read()
        sh = open(os.path.join(t, ".command.sh")).read()
        cuda = open(os.path.join(t, "cuda_env.txt")).read().strip()
        if args.engine == "apptainer":
            add("apptainer_nv", " --nv " in run, "")
            add("cuda_visible_devices_whitelisted", cuda == args.cuda_value, cuda)
        elif args.engine == "docker":
            add("docker_gpus", "--gpus all" in run, "")
        add("read_group_has_pu", "\\tPU:%s'" % args.sample in sh, "")
        add("dry_run_flag", "--dry-run" in sh, "")
        log = open(os.path.join(t, args.prefix + ".parabricks.log")).read()
        if args.pbrun:
            add("dry_run_passed", "All dry run checks passed" in log, "")
            add("unpaired_override_reported", "overriding default value for `-U`" in log, "")
        else:
            add("dry_run_skipped_without_pbrun", "pbrun not found, dry run skipped" in log, "")
        add("bwa_options", "--bwa-options '-U 17 -K 10000000'" in sh, "")
        add("low_memory", "--low-memory" in sh, "")
        if args.markdup == "picard":
            add("picard_mode_passes_no_markdups", "--no-markdups" in sh and "--out-duplicate-metrics" not in sh and "--optical-duplicate-pixel-distance" not in sh, "")
        else:
            add(args.markdup + "_mode_marks_in_parabricks", "--no-markdups" not in sh and "--out-duplicate-metrics" in sh and "--optical-duplicate-pixel-distance 2500" in sh, "")
    n = args.samples
    picard = process_dirs(args.work_dir, "PICARD_MARKDUPLICATES")
    add("picard_tasks", len(picard) == (0 if args.markdup == "parabricks" else n), len(picard))
    index = process_dirs(args.work_dir, "SAMTOOLS_INDEX")
    add("samtools_index_tasks", len(index) == len(picard), len(index))
    dupc = process_dirs(args.work_dir, "DUP_COMPARE")
    add("dup_compare_tasks", len(dupc) == (n if args.markdup == "both" else 0), len(dupc))
    for proc in ("FRAGMENT_FILTER", "METHYLDACKEL_EXTRACT", "SAMTOOLS_CRAM", "PACKAGE_MANIFEST"):
        add("%s_tasks" % proc.lower(), len(process_dirs(args.work_dir, proc)) == n, "")
    for row in rows:
        sys.stdout.write("%-45s %s  %s\n" % row)
    if any(r[1] != "PASS" for r in rows):
        sys.stderr.write("STOP stub checks failed\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
