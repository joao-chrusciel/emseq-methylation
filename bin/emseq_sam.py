"""Shared helpers for the emseq-realign bin scripts.

The scripts read alignments through samtools, as SAM text on a pipe, so the
only requirement inside a container is a samtools binary and Python 3.9 or
later. Records are handled as bytes, which avoids decoding every line.
"""

import ctypes
import hashlib
import multiprocessing
import os
import signal
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

PR_SET_PDEATHSIG = 1


class PipelineCheckError(Exception):
    """A check failed; the message is printed after STOP and the script exits non-zero."""


def _die_with_parent(parent):
    zero = ctypes.c_ulong(0)
    if ctypes.CDLL(None, use_errno=True).prctl(PR_SET_PDEATHSIG, ctypes.c_ulong(signal.SIGKILL), zero, zero, zero) != 0:
        err = ctypes.get_errno()
        raise OSError(err, "prctl(PR_SET_PDEATHSIG, SIGKILL) failed in pool worker %d: %s" % (os.getpid(), os.strerror(err)))
    if os.getppid() != parent:
        raise PipelineCheckError("pool worker %d: its parent %d ended before the worker set its death signal" % (os.getpid(), parent))


def _stop_pool(pool):
    procs = list((pool._processes or {}).values())
    pool.shutdown(wait=False, cancel_futures=True)
    for p in procs:
        p.terminate()


def ordered_map(func, jobs, workers):
    pool = ProcessPoolExecutor(
        max_workers=max(1, int(workers)),
        mp_context=multiprocessing.get_context("fork"),
        initializer=_die_with_parent,
        initargs=(os.getpid(),),
    )
    finished = False
    try:
        for result in pool.map(func, jobs):
            yield result
        finished = True
    except BrokenProcessPool as exc:
        procs = list((pool._processes or {}).values())
        pool.shutdown(wait=True)
        codes = ", ".join(str(p.exitcode) for p in procs) or "none"
        if any(p.exitcode == 0 for p in procs):
            raise PipelineCheckError(
                "the workers of the pool ended at start, probably refused by its initializer, which ends a worker "
                "whose prctl(PR_SET_PDEATHSIG) fails or whose parent has changed (exit codes of the %d workers: %s; "
                "0 is a worker that returned before its first task, a negative code the signal that ended a worker); "
                "the reason is in the 'Exception in initializer' lines of standard error; the pool does not start a "
                "new worker, so the script stops: %s" % (len(procs), codes, exc)
            )
        raise PipelineCheckError(
            "a worker process of the pool died before it returned its result (exit codes of the %d workers: %s; "
            "a negative code is the signal that ended the worker); the pool does not start a new worker, so the "
            "script stops: %s" % (len(procs), codes, exc)
        )
    finally:
        if finished:
            pool.shutdown(wait=True)
        else:
            _stop_pool(pool)


def run_text(args):
    """Run a command and return its standard output as text; raise on a non-zero exit."""
    res = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if res.returncode != 0:
        raise PipelineCheckError(
            "command failed (exit %d): %s\n%s"
            % (res.returncode, " ".join(args), res.stderr.decode(errors="replace"))
        )
    return res.stdout.decode()


def idxstats(path, samtools="samtools"):
    """Return a list of (name, length, mapped, unmapped) rows from samtools idxstats."""
    rows = []
    for line in run_text([samtools, "idxstats", path]).splitlines():
        if not line:
            continue
        name, length, mapped, unmapped = line.split("\t")
        rows.append((name, int(length), int(mapped), int(unmapped)))
    return rows


def idxstats_file(path):
    """Read a saved samtools idxstats table into (name, length, mapped, unmapped) rows."""
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            name, length, mapped, unmapped = line.split("\t")
            rows.append((name, int(length), int(mapped), int(unmapped)))
    return rows


def regions_with_records(path, samtools="samtools"):
    """Return (regions, total) where regions are the contigs holding records, in header order.

    The unplaced unmapped records are the region '*'. Every record of a
    coordinate-sorted, indexed file belongs to exactly one of these regions.
    """
    regions = []
    total = 0
    for name, _length, mapped, unmapped in idxstats(path, samtools):
        n = mapped + unmapped
        total += n
        if n:
            regions.append(name)
    return regions, total


class SamStream:
    """Iterate over the SAM lines (bytes, newline removed) printed by a samtools view command."""

    def __init__(self, args):
        self.args = list(args)
        self.proc = subprocess.Popen(self.args, stdout=subprocess.PIPE, bufsize=1 << 20)

    def __iter__(self):
        for line in self.proc.stdout:
            yield line.rstrip(b"\n")

    def close(self):
        """Wait for samtools and raise if it failed."""
        self.proc.stdout.close()
        rc = self.proc.wait()
        if rc != 0:
            raise PipelineCheckError("samtools exited %d: %s" % (rc, " ".join(self.args)))


def view_args(samtools, path, region=None, reference=None, extra=()):
    """Build a samtools view command that prints records without a header or a new @PG line."""
    args = [samtools, "view", "--no-PG"]
    if reference:
        args += ["-T", reference]
    args += list(extra)
    args.append(path)
    if region is not None:
        args.append(region)
    return args


def canonical_record(line):
    """Return the record with its optional tags sorted, so that tag order does not matter."""
    fields = line.split(b"\t")
    if len(fields) < 11:
        raise PipelineCheckError("SAM line with fewer than 11 fields: %r" % line[:200])
    fixed = fields[:11]
    tags = sorted(fields[11:])
    return b"\t".join(fixed + tags)


def sha256_file(path, block=1 << 22):
    """Return the SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(block)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def read_tsv_pairs(path):
    """Read a two-column metric/value TSV, skipping a header line named metric."""
    out = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            key, value = line.split("\t", 1)
            if key == "metric":
                continue
            out[key] = value
    return out


def stop(message, code=1):
    """Print a STOP line on standard error and exit."""
    sys.stderr.write("STOP %s\n" % message)
    sys.exit(code)
