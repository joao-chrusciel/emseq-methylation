# Outputs

Each step writes into one folder, the reference step under `genomes_root/<reference_name>/` and the processing step under `results_root/<run_id>/`, with one folder per sample. Every file of a sample starts with `<sample>.<label>.` (the prefix, `S01.emseq.` with the default label), so the files of two samples or two runs never share a name, and `contents.tsv` lists every file of the sample folder with its size and SHA-256.

## Table of contents

1. [Reference folder](#reference-folder)
1. [Run folder](#run-folder)
1. [Sample folder](#sample-folder)
1. [Tables](#tables)

## Reference folder

| File | Content |
|---|---|
| `<name>.fa` | the genome under its new names, then the spike-ins, in lines of 60 bases |
| `<name>.fa.fai`, `<name>.dict` | samtools index and sequence dictionary (with the `M5` of each contig) |
| `<name>.contigs.tsv` | `name`, `length`, `md5`, `sha512t24u`, `accession`, `role`, `source_name`, `source_file` of each contig |
| `BwamethIndex/` | a copy of `<name>.fa` and the six `<name>.fa.bwameth.c2t*` files of the converted index |
| `build_report.txt` | genome file, contig count, bases and contigs per role |
| `verify_report.txt` | the check of the `.fai` and `.dict` against the contigs table |
| `<name>.versions.tsv` | process, tool and version of every tool of the step |
| `SHA256SUMS` | SHA-256 of every file above, checked with `sha256sum -c` before the step ends |
| `pipeline_info/` | trace, report and timeline of the launch |

## Run folder

| File | Content |
|---|---|
| `<sample>/` | the files of one sample (below) |
| `qc_summary_<run_id>.tsv` | the `qc_summary.tsv` of every sample in one table, with a `sample` column first |
| `pipeline_info/` | `trace_<stamp>.tsv`, `report_<stamp>.html` and `timeline_<stamp>.html` of each launch, `<stamp>` being the launch time |

With `stop_after trim` the sample folder holds only `trimmed/` (the trimmed pairs), and with `stop_after align` only `aligned/` (the aligned BAM, its index and the aligner's log).

## Sample folder

The names below drop the prefix (`cram` stands for `S01.emseq.cram`).

### Methylation calls

| File | Content |
|---|---|
| `CpG.bedGraph.gz`, `CHG.bedGraph.gz`, `CHH.bedGraph.gz` | MethylDackel bedGraphs, BGZF: a track line, then contig, start (0-based), end, methylation percentage, methylated and unmethylated read counts of each cytosine with at least one call |
| `methyldackel.log` | standard error of `MethylDackel extract` |
| `mbias_<context>.txt`, `mbias_<context>.log` | M-bias table (methylation by read position, for OT and OB, read 1 and read 2) and log, for CpG, CHG and CHH |
| `mbias_<context>_OT.svg`, `mbias_<context>_OB.svg` | M-bias plots drawn by MethylDackel |

### Alignments

| File | Content |
|---|---|
| `cram`, `cram.crai` | final alignments (after the filter and duplicate marking) as CRAM 3.1, all tags kept, which needs the reference FASTA to be read |
| `removed.cram`, `removed.cram.crai` | every record of the fragments removed by the filter (with `keep_removed true`) |
| `cram_format.txt` | `htsfile` output, which must report CRAM version 3.1 |
| `cram_check.tsv` | the record-by-record comparison of each CRAM with its BAM (see [Tables](#tables)) |

### Trimming and alignment logs

| File | Content |
|---|---|
| `trim_galore.log` | console output of Trim Galore, with its adapter and poly-G detection |
| `R1.trimming_report.txt`, `.json`, `R2.trimming_report.txt`, `.json` | Trim Galore reports of each read |
| `R1_fastqc.html`, `.zip`, `R2_fastqc.html`, `.zip` | FastQC of the trimmed reads (only with `trim_fastqc true`) |
| `bwameth.log` or `parabricks.log` | aligner log, with the full bwa command |

### Fragment filter and duplicates

| File | Content |
|---|---|
| `filter_counts.tsv` | `metric`, `value`: records scanned, candidates and dropped fragments by rule, tags missing, pass 2 counts and the filter's own checks |
| `filter_pass2.json` | samtools `--save-counts` of pass 2 (records processed, accepted and rejected) |
| `drop_reasons.tsv.gz` | one row per dropped fragment: `qname`, `xs_r1`, `xs_r2` (XS − AS of each read, when present), `dark_fraction`, `dark_run`, `r2_unmapped`, `proper_pair` |
| `markdup_metrics.txt`, `markdup.log` | Picard metrics and log (modes `picard` and `both`) |
| `pb_duplicate_metrics.txt` | Parabricks duplicate metrics (modes `parabricks` and `both`) |
| `dup_compare.tsv` | `metric`, `value`: agreement between Parabricks and Picard (mode `both`) |

### QC

| File | Content |
|---|---|
| `aligned.flagstat.txt` | flagstat of the aligned BAM, before the filter |
| `flagstat.txt`, `stats.txt`, `idxstats.tsv` | flagstat, samtools stats and idxstats of the final BAM |
| `spikein.tsv` | `metric`, `value`: the sample, lambda calls and conversion in each context, pUC19 CpG calls and methylation, pUC19 CH calls and conversion, the share of mapped records on each spike-in |
| `contig_calls.tsv` | `contig`, `context`, `lines`, `methylated`, `unmethylated`, `calls` |
| `qc_summary.tsv` | the integrity gates (see [Tables](#tables)) |

### Manifest

| File | Content |
|---|---|
| `versions.tsv` | `process`, `tool`, `version` of every tool that ran on the sample |
| `fingerprint.tsv` | `metric`, `value`: SHA-256 and line count of each uncompressed bedGraph, canonical SHA-256 and record count of each CRAM, and the filter counts |
| `contents.tsv` | `name`, `bytes`, `sha256`, `kind` of every file of the sample folder, except itself |

## Tables

`qc_summary.tsv` has the columns `check`, `status`, `observed`, `expected` and `note`. A `status` of `PASS` or `FAIL` belongs to an integrity gate, and `INFO` rows record what was seen without a gate (the sample name, the poly-G setting, the reads and bases poly-G trimming removed, the adapter found). The run stops on the first sample with a `FAIL`, so a published table has none. What each gate checks is in [`pipeline_notes.md`](pipeline_notes.md#qc).

`cram_check.tsv` has one row per CRAM (`label` is `main` or `removed`) with the columns `bam`, `cram`, `bam_records`, `cram_records`, `header_equal`, `bam_canonical_sha256`, `cram_canonical_sha256`, `status` and `first_problem`, which joins every problem found with `; ` when the status is not `PASS`.

`fingerprint.tsv` identifies the content and not the file: two runs that wrote the same calls and alignments with different compression give the same fingerprint, while their `contents.tsv` differ. A rerun of a sample can therefore be compared with the first run by its fingerprint.
