import os
import shlex
import signal
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.abspath(os.path.join(HERE, "..", "..", "src", "bin"))
SHOW_RESOURCE_WARNINGS = ["-W", "default::ResourceWarning"]
CHILD_PYTHON = [sys.executable, "-B", "-W", "error::DeprecationWarning"] + SHOW_RESOURCE_WARNINGS

RUNNER = r"""
import os
import sys
import threading

sys.path.insert(0, sys.argv[1])
mode, module, argv = sys.argv[2], sys.argv[3], sys.argv[4:]
forks = []
os.register_at_fork(before=lambda: forks.append((len(os.listdir("/proc/self/task")), int(threading.get_native_id() == os.getpid()))))


def dead_worker(*args, **kwargs):
    os._exit(1)


if mode == "die_at_start":
    import concurrent.futures.process

    concurrent.futures.process._process_worker = dead_worker
try:
    __import__(module).main(argv)
finally:
    sys.stderr.write("FORK_THREADS %s\n" % " ".join(str(n) for n, _main in forks))
    sys.stderr.write("FORK_MAIN %s\n" % " ".join(str(main) for _n, main in forks))
"""


def pass_on_resource_warnings(err):
    text = err.decode(errors="replace") if isinstance(err, bytes) else err
    for line in text.splitlines():
        if "ResourceWarning" in line:
            sys.stderr.write("child Python: %s\n" % line)
    return text


def run_script(module, argv, mode="plain", env=None, timeout=60):
    cmd = CHILD_PYTHON + ["-c", RUNNER, BIN, mode, module] + [str(a) for a in argv]
    full_env = dict(os.environ)
    full_env.update(env or {})
    t0 = time.monotonic()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=full_env, start_new_session=True)
    try:
        out, err = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        out, err = proc.communicate()
        pass_on_resource_warnings(err)
        raise AssertionError("%s did not end within %d s; stderr: %s" % (module, timeout, err[-2000:].decode(errors="replace")))
    return proc.returncode, pass_on_resource_warnings(err), time.monotonic() - t0


def fork_threads(stderr):
    for line in stderr.splitlines():
        if line.startswith("FORK_THREADS"):
            return line.split()[1:]
    return None


def fork_main(stderr):
    for line in stderr.splitlines():
        if line.startswith("FORK_MAIN"):
            return line.split()[1:]
    return None


def fake_samtools_path(folder):
    path = os.path.join(folder, "samtools")
    with open(path, "w") as fh:
        fh.write("#!/bin/sh\nexec %s -B %s \"$@\"\n" % (shlex.quote(sys.executable), shlex.quote(os.path.abspath(__file__))))
    os.chmod(path, 0o755)
    return path


def record(qname, flag, rname, pos, seq, tags=(), mapq=60, cigar=None, rnext="=", pnext=None, tlen=0):
    unmapped = flag & 0x4
    fields = [
        qname,
        str(flag),
        rname,
        str(pos),
        "0" if unmapped else str(mapq),
        "*" if unmapped else (cigar or "%dM" % len(seq)),
        rnext,
        str(pos if pnext is None else pnext),
        str(tlen),
        seq,
        "I" * len(seq),
    ]
    return "\t".join(fields + list(tags))


def write_sam(path, contigs, records, extra_header=(), sq_extra=""):
    with open(path, "w") as fh:
        fh.write("@HD\tVN:1.6\tSO:coordinate\n")
        for name, length in contigs:
            fh.write("@SQ\tSN:%s\tLN:%d%s\n" % (name, length, sq_extra))
        for line in extra_header:
            fh.write(line + "\n")
        for r in records:
            fh.write(r + "\n")


def _read(path):
    header, records = [], []
    with open(path, "rb") as fh:
        for line in fh:
            line = line.rstrip(b"\n")
            if line:
                (header if line.startswith(b"@") else records).append(line)
    return header, records


def _idxstats(path):
    header, records = _read(path)
    counts = {}
    for r in records:
        f = r.split(b"\t")
        m, u = counts.get(f[2], (0, 0))
        if int(f[1]) & 0x4:
            u += 1
        else:
            m += 1
        counts[f[2]] = (m, u)
    out = sys.stdout.buffer
    for line in header:
        if line.startswith(b"@SQ"):
            tags = dict(t.split(b":", 1) for t in line.split(b"\t")[1:])
            m, u = counts.get(tags[b"SN"], (0, 0))
            out.write(b"%s\t%s\t%d\t%d\n" % (tags[b"SN"], tags[b"LN"], m, u))
    out.write(b"*\t0\t%d\t%d\n" % counts.get(b"*", (0, 0)))


def _env_region(name, region):
    v = os.environ.get(name, "")
    if not v:
        return None
    key, _sep, value = v.partition(":")
    return value if key.encode() == region else None


def _view(args):
    header_only = False
    exclude = 0
    keep = None
    names = None
    invert = False
    only_unplaced = False
    rest = []
    i = 0
    while i < len(args):
        a = args[i]
        if a == "-H":
            header_only = True
        elif a in ("-T", "-@"):
            i += 1
        elif a == "-e":
            i += 1
            if args[i] != 'rname=="*"':
                sys.stderr.write("fake samtools: unsupported filter expression %s\n" % args[i])
                return 2
            only_unplaced = True
        elif a == "-F":
            i += 1
            exclude = int(args[i], 0)
        elif a == "--keep-tag":
            i += 1
            keep = set(args[i].encode().split(b","))
        elif a == "-N":
            i += 1
            invert = args[i].startswith("^")
            with open(args[i].lstrip("^"), "rb") as fh:
                names = set(line.rstrip(b"\n") for line in fh if line.strip())
        elif a != "--no-PG":
            rest.append(a)
        i += 1
    header, records = _read(rest[0])
    out = sys.stdout.buffer
    if header_only:
        for line in header:
            out.write(line + b"\n")
        return 0
    region = rest[1].encode() if len(rest) > 1 else None
    if region is not None and _env_region("FAKE_SAMTOOLS_FAIL", region) is not None:
        return 3
    delay = _env_region("FAKE_SAMTOOLS_DELAY", region) if region is not None else None
    if delay:
        time.sleep(float(delay))
    chosen = []
    for r in records:
        f = r.split(b"\t")
        if region is not None and f[2] != region:
            continue
        if only_unplaced and f[2] != b"*":
            continue
        if int(f[1]) & exclude:
            continue
        if names is not None and (f[0] in names) == invert:
            continue
        if keep is not None:
            f = f[:11] + [t for t in f[11:] if t[:2] in keep]
        chosen.append(b"\t".join(f))
    if region is not None and _env_region("FAKE_SAMTOOLS_ENDLESS", region) is not None:
        line = (chosen or [r for r in records if r.split(b"\t")[2] == region])[0] + b"\n"
        try:
            while True:
                out.write(line)
                out.flush()
                time.sleep(0.02)
        except BrokenPipeError:
            os._exit(0)
    last = os.environ.get("FAKE_SAMTOOLS_CRAM_STAR_LAST", "")
    if last and region == b"*" and rest[0].endswith(".cram.sam"):
        chosen = chosen[-int(last):]
    for line in chosen:
        out.write(line + b"\n")
    return 0


def fake_samtools(argv):
    if argv[0] == "idxstats":
        _idxstats(argv[1])
        return 0
    if argv[0] == "view":
        return _view(argv[1:])
    sys.stderr.write("fake samtools: unsupported command %s\n" % " ".join(argv))
    return 2


if __name__ == "__main__":
    sys.exit(fake_samtools(sys.argv[1:]))
