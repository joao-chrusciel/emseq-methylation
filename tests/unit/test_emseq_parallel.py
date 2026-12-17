import os
import re
import signal
import subprocess
import tempfile
import time
import unittest

import pool_fixtures as pf

PROGRAM = r"""
import ctypes
import os
import sys
import time
import types

sys.path.insert(0, sys.argv[1])
import emseq_sam


def slow_square(x):
    time.sleep(0.1 * (5 - x))
    return x * x


def exit_on_two(x):
    if x == 2:
        os._exit(7)
    time.sleep(0.3)
    return x


def death_signal():
    v = ctypes.c_int(-1)
    zero = ctypes.c_ulong(0)
    ctypes.CDLL(None).prctl(2, ctypes.byref(v), zero, zero, zero)
    return v.value


def report_and_block(path):
    with open(path, "a") as fh:
        fh.write("%d %d\n" % (os.getpid(), death_signal()))
    time.sleep(120)


def late_libc(parent, path):
    libc = ctypes.CDLL(None, use_errno=True)

    def prctl(*args):
        with open(path, "a") as fh:
            fh.write("%d\n" % os.getpid())
        deadline = time.monotonic() + 30
        while os.getppid() == parent and time.monotonic() < deadline:
            time.sleep(0.01)
        return libc.prctl(*args)

    return types.SimpleNamespace(prctl=prctl)


mode = sys.argv[2]
if mode == "order":
    print(list(emseq_sam.ordered_map(slow_square, range(5), 3)))
elif mode == "empty":
    print(list(emseq_sam.ordered_map(slow_square, [], 3)), len(os.listdir("/proc/self/task")))
elif mode == "exit_in_task":
    try:
        list(emseq_sam.ordered_map(exit_on_two, range(6), 2))
    except emseq_sam.PipelineCheckError as exc:
        print("CHECK", exc)
        sys.exit(1)
    print("NO ERROR")
elif mode == "block":
    list(emseq_sam.ordered_map(report_and_block, [sys.argv[3]] * 3, 3))
elif mode == "late_prctl":
    parent = os.getpid()
    real = emseq_sam.ctypes
    emseq_sam.ctypes = types.SimpleNamespace(
        CDLL=lambda *args, **kwargs: late_libc(parent, sys.argv[3]),
        c_ulong=real.c_ulong,
        get_errno=real.get_errno,
    )
    list(emseq_sam.ordered_map(report_and_block, [sys.argv[4]] * 3, 3))
elif mode == "no_death_signal":
    emseq_sam.PR_SET_PDEATHSIG = -1
    try:
        list(emseq_sam.ordered_map(slow_square, range(3), 2))
    except emseq_sam.PipelineCheckError as exc:
        print("CHECK", exc)
        sys.exit(1)
    print("NO ERROR")
elif mode == "guard":
    pid = os.fork()
    if pid == 0:
        emseq_sam._die_with_parent(os.getppid())
        print("SIGNAL", death_signal(), flush=True)
        try:
            emseq_sam._die_with_parent(os.getpid())
        except emseq_sam.PipelineCheckError as exc:
            print("CHECK", exc, flush=True)
        os._exit(0)
    os.waitpid(pid, 0)
"""


def run(mode):
    cmd = pf.CHILD_PYTHON + ["-c", PROGRAM, pf.BIN, mode]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True)
    try:
        out, err = proc.communicate(timeout=60)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        _out, err = proc.communicate()
        pf.pass_on_resource_warnings(err)
        raise AssertionError("mode %s did not end within 60 s" % mode)
    pf.pass_on_resource_warnings(err)
    return proc.returncode, out.decode(), err.decode()


def running(pid):
    try:
        with open("/proc/%d/stat" % pid) as fh:
            state = fh.read().rsplit(")", 1)[1].split()[0]
    except (FileNotFoundError, ProcessLookupError):
        return False
    return state not in ("Z", "X")


class OrderedMap(unittest.TestCase):
    def test_results_keep_the_input_order(self):
        rc, out, err = run("order")
        self.assertEqual((rc, out.strip(), err), (0, "[0, 1, 4, 9, 16]", ""))

    def test_no_job_starts_no_worker(self):
        rc, out, err = run("empty")
        self.assertEqual((rc, out.strip(), err), (0, "[] 1", ""))

    def test_worker_dying_in_a_task_breaks_the_pool(self):
        rc, out, _err = run("exit_in_task")
        self.assertEqual(rc, 1, out)
        self.assertIn("CHECK a worker process of the pool died before it returned its result", out)
        self.assertRegex(out, re.compile(r"exit codes of the 2 workers: (7, -?\d+|-?\d+, 7);"))

    def test_workers_end_when_the_parent_is_killed(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "workers.txt")
            cmd = pf.CHILD_PYTHON + ["-c", PROGRAM, pf.BIN, "block", path]
            with open(os.path.join(d, "err.txt"), "wb") as err:
                proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=err, start_new_session=True)
            try:
                deadline = time.monotonic() + 30
                rows = []
                while len(rows) < 3 and time.monotonic() < deadline and proc.poll() is None:
                    time.sleep(0.05)
                    if os.path.exists(path):
                        with open(path) as fh:
                            rows = [line.split() for line in fh if line.endswith("\n")]
                if len(rows) < 3:
                    with open(os.path.join(d, "err.txt")) as fh:
                        self.fail("%d of 3 workers reported within 30 s: %s" % (len(rows), fh.read()))
                workers = [int(r[0]) for r in rows]
                os.kill(proc.pid, signal.SIGKILL)
                proc.wait()
                deadline = time.monotonic() + 10
                while any(running(w) for w in workers) and time.monotonic() < deadline:
                    time.sleep(0.05)
                left = [w for w in workers if running(w)]
            finally:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            with open(os.path.join(d, "err.txt")) as fh:
                pf.pass_on_resource_warnings(fh.read())
            self.assertEqual(left, [], "workers %s still run 10 s after the SIGKILL of their parent" % left)
            self.assertEqual([r[1] for r in rows], ["9"] * 3)

    def test_parent_killed_before_the_death_signal_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            late = os.path.join(d, "late.txt")
            tasks = os.path.join(d, "tasks.txt")
            err_path = os.path.join(d, "err.txt")
            cmd = pf.CHILD_PYTHON + ["-c", PROGRAM, pf.BIN, "late_prctl", late, tasks]
            with open(err_path, "wb") as err:
                proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=err, start_new_session=True)
            try:
                deadline = time.monotonic() + 30
                workers = []
                while len(workers) < 3 and time.monotonic() < deadline and proc.poll() is None:
                    time.sleep(0.05)
                    if os.path.exists(late):
                        with open(late) as fh:
                            workers = [int(line) for line in fh if line.endswith("\n")]
                if len(workers) < 3:
                    with open(err_path) as fh:
                        self.fail("%d of 3 workers reached prctl within 30 s: %s" % (len(workers), fh.read()))
                os.kill(proc.pid, signal.SIGKILL)
                proc.wait()
                deadline = time.monotonic() + 10
                while any(running(w) for w in workers) and time.monotonic() < deadline:
                    time.sleep(0.05)
                left = [w for w in workers if running(w)]
            finally:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            with open(err_path) as fh:
                errtext = fh.read()
            pf.pass_on_resource_warnings(errtext)
            self.assertEqual(left, [], "workers %s still run 10 s after their parent died before their prctl: %s" % (left, errtext))
            self.assertFalse(os.path.exists(tasks), "a worker took a task after its parent died: %s" % errtext)
            refusals = re.findall(r"PipelineCheckError: pool worker \d+: its parent %d ended before the worker set its death signal" % proc.pid, errtext)
            self.assertEqual(len(refusals), 3, errtext)

    def test_worker_without_death_signal_stops_the_pool(self):
        rc, out, err = run("no_death_signal")
        self.assertEqual(rc, 1, out + err)
        self.assertIn("CHECK the workers of the pool ended at start, probably refused by its initializer", out)
        self.assertRegex(out, re.compile(r"exit codes of the 2 workers: (0, -?\d+|-?\d+, 0);"))
        self.assertIn("the reason is in the 'Exception in initializer' lines of standard error", out)
        self.assertNotIn("died before it returned its result", out)
        self.assertIn("Exception in initializer", err)
        self.assertIn("prctl(PR_SET_PDEATHSIG, SIGKILL) failed in pool worker", err)
        self.assertIn("Invalid argument", err)

    def test_guard_sets_the_signal_and_refuses_another_parent(self):
        rc, out, err = run("guard")
        self.assertEqual(rc, 0, out + err)
        lines = out.splitlines()
        self.assertEqual(lines[0], "SIGNAL 9", out + err)
        self.assertRegex(lines[1], r"^CHECK pool worker \d+: its parent \d+ ended before the worker set its death signal$")


if __name__ == "__main__":
    unittest.main()
