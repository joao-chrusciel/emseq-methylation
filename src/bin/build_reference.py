#!/usr/bin/env python3
"""Build and verify the reference of the pipeline: a genome plus the spike-ins.

build   reads the genome FASTA (plain or gzip) once. With --genome-contigs,
        every sequence must be listed there (source_name, name, role, and
        the optional accession, length and md5), and it is written under
        the new name with that role, after its length and MD5 are checked
        when the table gives them. Without it, the names are kept and the
        role comes from Ensembl headers (dna:chromosome is an
        assembled-molecule, anything else is unknown). The spike-ins are
        appended after each one is checked against --spikeins (name,
        accession, length, MD5 and SHA-256 of the upper-case sequence). The
        FASTA is written in lines of 60 bases, with a contigs table (name,
        length, md5, sha512t24u, accession, role, source_name, source_file).
verify  requires the .fai and the .dict written by samtools to list the
        contigs of the table in the same order and with the same lengths,
        and every M5 of the .dict to equal the md5 of the table.

See docs/pipeline_notes.md#reference.
"""

import argparse
import base64
import gzip
import hashlib
import os
import re

import emseq_sam

WIDTH = 60
NAME = re.compile(r"^[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*$")
ROLES = (
    "assembled-molecule",
    "unlocalized-scaffold",
    "unplaced-scaffold",
    "alt-scaffold",
    "fix-patch",
    "novel-patch",
    "spike-in",
    "unknown",
)
COLUMNS = ("name", "length", "md5", "sha512t24u", "accession", "role", "source_name", "source_file")


def open_text(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path)


def fasta_records(path):
    """Yield (header, sequence) for each record of a FASTA file, sequence without line breaks."""
    header = None
    chunks = []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:]
                chunks = []
            elif header is None:
                if line.strip():
                    raise emseq_sam.PipelineCheckError("%s does not start with a FASTA header" % path)
            else:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def digests(seq):
    """Return (md5, sha256, sha512t24u) of the upper-case sequence."""
    data = seq.upper().encode("ascii")
    sha512 = hashlib.sha512(data).digest()[:24]
    return (
        hashlib.md5(data).hexdigest(),
        hashlib.sha256(data).hexdigest(),
        base64.urlsafe_b64encode(sha512).decode("ascii"),
    )


def read_table(path, required):
    with open(path) as fh:
        lines = [line.rstrip("\r\n") for line in fh if line.strip()]
    if not lines:
        raise emseq_sam.PipelineCheckError("%s is empty" % path)
    header = lines[0].split("\t")
    missing = [c for c in required if c not in header]
    if missing:
        raise emseq_sam.PipelineCheckError("%s lacks the columns %s" % (path, ", ".join(missing)))
    rows = []
    for n, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != len(header):
            raise emseq_sam.PipelineCheckError("%s line %d has %d fields, the header has %d" % (path, n, len(fields), len(header)))
        rows.append(dict(zip(header, fields)))
    return rows


def ensembl_role(header):
    fields = header.split()
    return "assembled-molecule" if len(fields) > 1 and fields[1] == "dna:chromosome" else "unknown"


def read_genome_contigs(path):
    rows = read_table(path, ("source_name", "name", "role"))
    by_source = {}
    names = set()
    for row in rows:
        if row["source_name"] in by_source:
            raise emseq_sam.PipelineCheckError("%s lists %s twice" % (path, row["source_name"]))
        if row["name"] in names:
            raise emseq_sam.PipelineCheckError("%s uses the name %s twice" % (path, row["name"]))
        if row["role"] not in ROLES or row["role"] == "spike-in":
            raise emseq_sam.PipelineCheckError("%s gives %s the role '%s'" % (path, row["source_name"], row["role"]))
        by_source[row["source_name"]] = row
        names.add(row["name"])
    return by_source


def write_sequence(fh, header, seq):
    fh.write(">%s\n" % header)
    for i in range(0, len(seq), WIDTH):
        fh.write(seq[i:i + WIDTH] + "\n")


def check_name(name):
    if not NAME.match(name):
        raise emseq_sam.PipelineCheckError("'%s' is not a valid SAM reference name" % name)


def build(args):
    table = read_genome_contigs(args.genome_contigs) if args.genome_contigs else None
    spikeins = {row["name"]: row for row in read_table(args.spikeins, ("name", "accession", "length", "md5", "sha256"))}
    source_file = os.path.basename(args.genome)
    rows = []
    seen_sources = set()
    with open(args.fasta, "w") as out:
        for header, seq in fasta_records(args.genome):
            source = header.split()[0] if header.split() else ""
            if source in seen_sources:
                raise emseq_sam.PipelineCheckError("the genome has the sequence %s twice" % source)
            seen_sources.add(source)
            if not seq:
                raise emseq_sam.PipelineCheckError("the genome sequence %s is empty" % source)
            if table is not None:
                if source not in table:
                    raise emseq_sam.PipelineCheckError("%s is in the genome but not in %s" % (source, args.genome_contigs))
                name = table[source]["name"]
                role = table[source]["role"]
                accession = table[source].get("accession", "")
            else:
                name = source
                role = ensembl_role(header)
                accession = ""
            check_name(name)
            md5, _sha256, t24 = digests(seq)
            if table is not None:
                for label, got in (("length", str(len(seq))), ("md5", md5)):
                    expected = table[source].get(label, "")
                    if expected and got != expected:
                        raise emseq_sam.PipelineCheckError("genome sequence %s: %s %s, expected %s" % (source, label, got, expected))
            write_sequence(out, "%s %s" % (name, accession) if accession else name, seq)
            rows.append((name, len(seq), md5, t24, accession, role, source, source_file))
        if table is not None:
            absent = sorted(set(table) - seen_sources)
            if absent:
                raise emseq_sam.PipelineCheckError("%s lists sequences absent from the genome: %s" % (args.genome_contigs, ", ".join(absent)))
        for path in args.spikein:
            records = list(fasta_records(path))
            if len(records) != 1:
                raise emseq_sam.PipelineCheckError("%s must hold one sequence, not %d" % (path, len(records)))
            header, seq = records[0]
            fields = header.split()
            name = fields[0] if fields else ""
            if name not in spikeins:
                raise emseq_sam.PipelineCheckError("%s is not in %s" % (name, args.spikeins))
            want = spikeins[name]
            accession = fields[1] if len(fields) > 1 else ""
            md5, sha256, t24 = digests(seq)
            for label, got, expected in (
                ("accession", accession, want["accession"]),
                ("length", str(len(seq)), want["length"]),
                ("md5", md5, want["md5"]),
                ("sha256", sha256, want["sha256"]),
            ):
                if got != expected:
                    raise emseq_sam.PipelineCheckError("spike-in %s: %s %s, expected %s" % (name, label, got, expected))
            write_sequence(out, "%s %s" % (name, accession), seq.upper())
            rows.append((name, len(seq), md5, t24, accession, "spike-in", name, os.path.basename(path)))
    names = [r[0] for r in rows]
    repeated = sorted({n for n in names if names.count(n) > 1})
    if repeated:
        raise emseq_sam.PipelineCheckError("contig names used twice: %s" % ", ".join(repeated))
    with open(args.contigs, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            fh.write("\t".join(str(v) for v in row) + "\n")
    roles = {}
    for row in rows:
        roles[row[5]] = roles.get(row[5], 0) + 1
    print("genome\t%s" % source_file)
    print("contigs\t%d" % len(rows))
    print("bases\t%d" % sum(r[1] for r in rows))
    for role in sorted(roles):
        print("role\t%s\t%d" % (role, roles[role]))


def read_fai(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            rows.append((fields[0], int(fields[1])))
    return rows


def read_dict(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("@SQ"):
                continue
            tags = dict(f.split(":", 1) for f in line.rstrip("\n").split("\t")[1:] if ":" in f)
            rows.append((tags.get("SN"), int(tags.get("LN", -1)), tags.get("M5")))
    return rows


def verify(args):
    contigs = read_table(args.contigs, COLUMNS)
    expected = [(r["name"], int(r["length"])) for r in contigs]
    fai = read_fai(args.fai)
    if fai != expected:
        raise emseq_sam.PipelineCheckError("the .fai does not list the contigs of the table in order with their lengths")
    sq = read_dict(args.dict)
    if [(n, l) for n, l, _m in sq] != expected:
        raise emseq_sam.PipelineCheckError("the .dict does not list the contigs of the table in order with their lengths")
    for row, (name, _l, m5) in zip(contigs, sq):
        if m5 != row["md5"]:
            raise emseq_sam.PipelineCheckError("contig %s: M5 %s in the .dict, md5 %s in the table" % (name, m5, row["md5"]))
    print("contigs\t%d" % len(contigs))
    print("fai\tPASS")
    print("dict\tPASS")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build")
    b.add_argument("--genome", required=True)
    b.add_argument("--genome-contigs")
    b.add_argument("--spikeins", required=True)
    b.add_argument("--spikein", action="append", default=[])
    b.add_argument("--fasta", required=True)
    b.add_argument("--contigs", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--contigs", required=True)
    v.add_argument("--fai", required=True)
    v.add_argument("--dict", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "build":
            build(args)
        else:
            verify(args)
    except (emseq_sam.PipelineCheckError, OSError, ValueError, UnicodeDecodeError) as exc:
        emseq_sam.stop(str(exc))


if __name__ == "__main__":
    main()
