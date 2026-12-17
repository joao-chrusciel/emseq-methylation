#!/usr/bin/env python3
"""Per-contig call counts and spike-in metrics from the MethylDackel bedGraphs.

Reads the CpG, CHG and CHH bedGraphs once each and writes:

contig_calls.tsv  contig, context, lines, methylated, unmethylated, calls
spikein.tsv       metric/value rows: lambda conversion (1 - M/(M+U)) per
                  context, pUC19 CpG methylation and CH conversion, and the
                  share of mapped reads on each spike-in (from idxstats)

It only reports; no threshold is applied (docs/pipeline_notes.md#qc).
"""

import argparse
import gzip

import emseq_sam

CONTEXTS = ("CpG", "CHG", "CHH")


def count_bedgraph(path):
    """Return {contig: [lines, methylated, unmethylated]} for one MethylDackel bedGraph."""
    out = {}
    order = []
    with gzip.open(path, "rb") as fh:
        first = True
        for line in fh:
            if first:
                first = False
                if line.startswith(b"track"):
                    continue
            chrom, rest = line.split(b"\t", 1)
            parts = rest.rsplit(b"\t", 2)
            m = int(parts[1])
            u = int(parts[2])
            rec = out.get(chrom)
            if rec is None:
                rec = out[chrom] = [0, 0, 0]
                order.append(chrom)
            rec[0] += 1
            rec[1] += m
            rec[2] += u
    return {k.decode(): out[k] for k in order}


def conversion(m, u):
    return "%.6f" % (1 - m / (m + u)) if m + u else "NA"


def beta(m, u):
    return "%.6f" % (m / (m + u)) if m + u else "NA"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cpg", required=True)
    parser.add_argument("--chg", required=True)
    parser.add_argument("--chh", required=True)
    parser.add_argument("--idxstats", required=True)
    parser.add_argument("--lambda-contig", default="phage_lambda")
    parser.add_argument("--puc19-contig", default="plasmid_puc19c")
    parser.add_argument("--sample", required=True)
    parser.add_argument("--out-spikein", required=True)
    parser.add_argument("--out-contigs", required=True)
    args = parser.parse_args(argv)
    per_context = {
        "CpG": count_bedgraph(args.cpg),
        "CHG": count_bedgraph(args.chg),
        "CHH": count_bedgraph(args.chh),
    }
    with open(args.out_contigs, "w") as fh:
        fh.write("contig\tcontext\tlines\tmethylated\tunmethylated\tcalls\n")
        for ctx in CONTEXTS:
            for contig, (lines, m, u) in per_context[ctx].items():
                fh.write("%s\t%s\t%d\t%d\t%d\t%d\n" % (contig, ctx, lines, m, u, m + u))
    idx = emseq_sam.idxstats_file(args.idxstats)
    mapped_total = sum(m for _n, _l, m, _u in idx)
    mapped = {n: m for n, _l, m, _u in idx}
    rows = [("sample", args.sample)]
    for ctx in CONTEXTS:
        _lines, m, u = per_context[ctx].get(args.lambda_contig, [0, 0, 0])
        rows.append(("lambda_%s_calls" % ctx, m + u))
        rows.append(("lambda_%s_conversion" % ctx, conversion(m, u)))
    _lines, m, u = per_context["CpG"].get(args.puc19_contig, [0, 0, 0])
    rows.append(("puc19_CpG_calls", m + u))
    rows.append(("puc19_CpG_methylation", beta(m, u)))
    m_ch = u_ch = 0
    for ctx in ("CHG", "CHH"):
        _lines, m, u = per_context[ctx].get(args.puc19_contig, [0, 0, 0])
        m_ch += m
        u_ch += u
    rows.append(("puc19_CH_calls", m_ch + u_ch))
    rows.append(("puc19_CH_conversion", conversion(m_ch, u_ch)))
    rows.append(("mapped_records_total", mapped_total))
    for label, contig in (("lambda", args.lambda_contig), ("puc19", args.puc19_contig)):
        n = mapped.get(contig, 0)
        rows.append(("%s_mapped_records" % label, n))
        rows.append(("%s_mapped_share" % label, "%.8f" % (n / mapped_total) if mapped_total else "NA"))
    with open(args.out_spikein, "w") as fh:
        fh.write("metric\tvalue\n")
        for key, value in rows:
            fh.write("%s\t%s\n" % (key, value))


if __name__ == "__main__":
    main()
