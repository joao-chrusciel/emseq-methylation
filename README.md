# emseq-methylation

A Nextflow pipeline for enzymatic methyl-seq (EM-seq) on Illumina paired-end reads, from FASTQ to CpG, CHG and CHH methylation calls, a verified CRAM archive and a set of integrity checks for each sample.

This pipeline measures how much of each cytosine of the genome carries a methyl group, starting from the reads of an EM-seq library and ending with one bedGraph per cytosine context (CpG, CHG and CHH, where H is any base but G) ready for statistics in R. It was written for whole-genome EM-seq of mouse and human samples, where two artefacts of the library and the sequencer (read 2 with no signal, and mates aligned next to their partner although they fit better elsewhere) reach the calls unless they are removed, and where every step has to leave enough records behind for the result to be checked later.

## Table of contents

1. [Description](#description)
1. [Workflow](#workflow)
1. [Requirements](#requirements)
1. [Installation](#installation)
1. [Usage](#usage)
1. [Outputs](#outputs)
1. [Main parameters](#main-parameters)
1. [Testing](#testing)
1. [Compute resources](#compute-resources)
1. [Reproducibility](#reproducibility)
1. [Documentation](#documentation)
1. [Citation](#citation)
1. [License](#license)
1. [Contributing](#contributing)

## Description

EM-seq (enzymatic methyl-seq, the NEB method that converts unmethylated cytosines with TET2 and APOBEC instead of bisulfite) gives reads in which every unmethylated C reads as T, so the methylation of a cytosine is the share of reads that still show C at that position. The pipeline takes the paired reads of one or more samples, trims them, aligns them to an in-silico converted reference with bwa-meth (or with its GPU implementation in NVIDIA Parabricks), removes two kinds of artefactual fragments, marks duplicates, extracts the methylation calls with MethylDackel and archives the alignments as CRAM.

The processing follows the usual shape of EM-seq and bisulfite pipelines such as nf-core/methylseq, with which it shares the aligner and the caller, and adds three things that we needed and did not find together elsewhere. First, a fragment filter that removes whole fragments (every record with the read name) for chimeric pairs and for "dark" read 2, both described in [`docs/pipeline_notes.md`](docs/pipeline_notes.md#read-filter). Second, a CRAM that is checked record by record against the BAM it came from, so that the BAM can be deleted. Third, integrity gates that stop the run when the counts of consecutive steps disagree, followed by a manifest with the SHA-256 of every output file. A benchmark against nf-core/methylseq on public data (EpiQC/SEQC2 NA12878 EM-seq) is planned and will be reported in the paper of the pipeline (ref).

Features:

- **Two aligners, one argument set:** bwa-meth 0.2.10 runs on CPU and is the default. Parabricks `fq2bam_meth` 4.8.0-1 runs the same algorithm on one GPU, with the same read group and bwa options, so the two outputs can be compared (see [`docs/pipeline_notes.md`](docs/pipeline_notes.md#gpu-cpu-comparison)).
- **Fragment filter:** a fragment is removed when a primary record has a better alignment elsewhere (XS above AS) or when read 2 is mostly G or starts with a run of G (the colour of no signal on two-colour instruments). The removed fragments are kept in their own CRAM, so nothing is lost.
- **Duplicate marking after the filter:** Picard marks duplicates on the filtered BAM, so that a duplicate set never loses its representative to the filter. Parabricks marking and a comparison of both are options.
- **Verified archive:** the final alignments are written as CRAM 3.1 and read back record by record before the run ends.
- **Integrity gates and manifest:** the run stops when reads go missing between steps, and each sample folder ends with a list of its files, their sizes and their SHA-256.
- **Reference step:** the pipeline builds its own reference (genome plus the lambda and pUC19 spike-ins of the EM-seq kit, each checked against its accession and checksums) and the bwa-meth index.
- **Workstation or cluster:** the same code runs on one workstation (profile `local`) or on a Slurm cluster (profile `slurm`), with Docker, Apptainer or Singularity, and every image is pinned by digest.

## Workflow

The pipeline has two steps, chosen with `--step`. The reference step runs once per genome, and the processing step runs once per batch of samples.

```
--step reference
  genome FASTA (+ contigs table) + spike-ins
    -> REFERENCE_BUILD      FASTA with renamed contigs and roles, contigs table
    -> REFERENCE_INDEX      .fai and .dict, checked against the table
    -> BWAMETH_INDEX        bwa-meth index (in-silico converted reference)
    -> REFERENCE_CHECKSUMS  SHA256SUMS and tool versions

--step processing (one branch per sample of the samplesheet)
  FASTQ pairs (one or more lanes)
    -> CAT_FASTQ                     lanes of a sample joined
    -> TRIM_GALORE                   adapters, quality, fixed clips
    -> BWAMETH_ALIGN or PARABRICKS_FQ2BAM_METH
    -> FRAGMENT_FILTER               chimeric and dark-read fragments removed
    -> PICARD_MARKDUPLICATES         duplicates marked (Picard modes)
    -> METHYLDACKEL_EXTRACT          CpG, CHG and CHH bedGraphs
    -> METHYLDACKEL_MBIAS            methylation by read position
    -> SAMTOOLS_CRAM + CRAM_VERIFY   CRAM 3.1, read back against the BAM
    -> BAM_QC + SPIKEIN_QC           flagstat, stats, idxstats, spike-in metrics
    -> QC_SUMMARY                    integrity gates (stops on failure)
    -> PACKAGE_MANIFEST              versions, fingerprint, contents with SHA-256
  -> COHORT_QC                       one QC table for the run
```

Each module, with the reasons behind its options, is described in [`docs/pipeline_notes.md`](docs/pipeline_notes.md).

## Requirements

- Nextflow 26.10.7 or newer, with Java 17 or newer.
- One container engine: Docker, Apptainer or Singularity.
- For the Parabricks aligner only: one NVIDIA GPU with the driver that Parabricks 4.8 asks for, and acceptance of the NVIDIA licence of the Parabricks image, which the pipeline pulls from `nvcr.io` and does not redistribute.
- For a mouse or human genome: about 32 GB of memory for the index, and up to 28 GB per task with bwa-meth or 60 GB for the Parabricks task (see [Compute resources](#compute-resources)).

## Installation

### 1 Clone the repository

```bash
git clone https://github.com/joao-chrusciel/emseq-methylation.git
cd emseq-methylation
```

The commands below are run from the root of the repository, because the example parameter files give their paths relative to it.

### 2 Pull the images

Nothing has to be built: every process runs in a public image (biocontainers on quay.io, and Parabricks on nvcr.io) pinned by its digest in [`src/nextflow.config`](src/nextflow.config) and listed with its tag in [`containers/versions.txt`](containers/versions.txt). Nextflow pulls them at the first run. On a cluster without internet on the compute nodes, pull them once on a login node (for Apptainer, `NXF_APPTAINER_CACHEDIR` points to the folder that keeps them).

### 3 Build the reference

```bash
wget https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna.primary_assembly.fa.gz
nextflow run src/main.nf -profile local,docker \
    -params-file parameters/mouse_grcm39/reference.yaml \
    --genome_fasta Mus_musculus.GRCm39.dna.primary_assembly.fa.gz \
    --genomes_root /path/to/genomes
```

This writes `/path/to/genomes/GRCm39_ens116_ucsc_lambda_puc19/` with the FASTA, its indexes, the contigs table, the bwa-meth index and `SHA256SUMS`. The mouse example renames the Ensembl sequences to UCSC names (`chr1`, `chrM`) and checks each one against the length and MD5 in [`references/genome_contigs/GRCm39_ensembl_to_ucsc.tsv`](references/genome_contigs/GRCm39_ensembl_to_ucsc.tsv). The human example keeps the Ensembl names. Details in [`docs/pipeline_notes.md`](docs/pipeline_notes.md#reference).

## Usage

### Samplesheet

The samplesheet is a CSV with one row per pair of FASTQ files:

```csv
sample,fastq_1,fastq_2,library,lane
S01,/data/S01_L001_R1.fastq.gz,/data/S01_L001_R2.fastq.gz,LIB01,L001
S01,/data/S01_L002_R1.fastq.gz,/data/S01_L002_R2.fastq.gz,LIB01,L002
S02,/data/S02_R1.fastq.gz,/data/S02_R2.fastq.gz,,
```

- **sample:** starts with a letter and uses letters, digits, `_` or `-`. Rows of the same sample are joined in the order of `lane` before trimming.
- **fastq_1, fastq_2:** gzip FASTQ files (`.fastq.gz` or `.fq.gz`), absolute or relative to the samplesheet.
- **library (optional):** goes into the `LB` field of the read group, which Picard uses to group duplicates. A sample has one library, and the sample name is used when the column is empty.
- **lane (optional):** must differ between the rows of a sample.

A template is in [`references/samplesheet_template.csv`](references/samplesheet_template.csv).

### Running each step

```bash
nextflow run src/main.nf -profile local,docker \
    -params-file parameters/mouse_grcm39/processing.yaml \
    --genomes_root /path/to/genomes \
    --samplesheet /path/to/samplesheet.csv \
    --run_id run01 \
    --results_root /path/to/results
```

With a GPU, `parameters/mouse_grcm39/processing_parabricks.yaml` aligns with Parabricks instead. A run that stopped can be resumed with `-resume`. A new launch never publishes into the folder of a sample that already exists under `results_root/run_id`, so a second run of the same samples needs another `run_id`.

### Profiles

Two kinds of profile are combined with a comma, one for where the tasks run and one for the container engine:

| Profile | Use |
|---|---|
| `local` | all tasks on this machine, capped at its CPUs and memory |
| `slurm` | one Slurm job per task; `--slurm_queue`, `--slurm_options`, and for the GPU task `--slurm_gpu_queue` and `--slurm_gpu_options` |
| `docker`, `apptainer`, `singularity` | the container engine, with the GPU option of each engine on the Parabricks task |
| `test` | the small test data of `tests/data` (stub runs only) |

## Outputs

```
results_root/run_id/
├── S01/                       one folder per sample, every file named S01.emseq.*
│   ├── S01.emseq.CpG.bedGraph.gz, .CHG.bedGraph.gz, .CHH.bedGraph.gz
│   ├── S01.emseq.cram, .cram.crai              final alignments
│   ├── S01.emseq.removed.cram, .crai           fragments removed by the filter
│   ├── S01.emseq.qc_summary.tsv                integrity gates
│   ├── S01.emseq.spikein.tsv                   lambda conversion, pUC19 methylation
│   ├── S01.emseq.contents.tsv                  every file with bytes and SHA-256
│   └── ...                                     reports, logs, metrics, M-bias
├── qc_summary_run_id.tsv      the gates of every sample in one table
└── pipeline_info/             trace, report and timeline of each launch
```

The bedGraphs are the MethylDackel format (contig, start, end, methylation percentage, methylated and unmethylated counts) compressed with BGZF, which `zcat` and R's `gzfile` read. Decoding the CRAM needs the exact FASTA of the reference step, so keep the reference folder with the results. Every file is described in [`docs/outputs.md`](docs/outputs.md).

## Main parameters

| Parameter | Default | Meaning |
|---|---|---|
| `step` | `processing` | `reference` or `processing` |
| `samplesheet` | | CSV of samples and FASTQ files |
| `run_id` | | name of the run folder under `results_root` |
| `genomes_root`, `reference_name` | `genomes`, | where the reference step writes and the processing step reads the reference |
| `aligner` | `bwameth` | `bwameth` (CPU) or `parabricks` (GPU) |
| `markdup` | `picard` | `picard`, `parabricks` or `both` (both needs Parabricks) |
| `filter_enabled` | `true` | removes chimeric and dark-read fragments |
| `trim_clip_r2`, `trim_three_prime_clip_r1` | `15`, `10` | fixed clips of the 5' end of read 2 and the 3' end of read 1 |
| `md_min_mapq`, `md_min_phred` | `10`, `5` | MAPQ and base quality for a call |
| `md_nOT`, `md_nOB` | empty | bases left out of the calls at each read end, from the M-bias |
| `calls_check_skip` | `chrY` | contigs left out of the per-contig calls gate |

Every parameter, with its range and its reason, is in [`docs/parameters.md`](docs/parameters.md). An unknown parameter stops the run before any task starts, so a typo never falls back to a default.

## Testing

The unit tests of the Python scripts run with `python -m pytest tests/unit`. A stub run (`nextflow run src/main.nf -profile test -stub-run`, with `--step reference` for the reference step) checks the wiring of each step without data or images, and the GitHub Actions workflow runs the stubs of both steps, the lint and the stub of every example parameter file at each push to `main` and at each pull request. What each test covers, and the end-to-end test on simulated reads, is in [`tests/README.md`](tests/README.md).

## Compute resources

Each process has one of six labels (`cpu_low`, `cpu_mid`, `cpu_high`, `memory_high`, `gpu` and `index`), whose sizes in [`src/nextflow.config`](src/nextflow.config) come from the first deployment of the pipeline on mouse whole-genome EM-seq with Parabricks and Picard. Two of them have a weaker basis: the Parabricks task was raised to 60 GB because its bwa process alone held about 46 GiB on a mouse sample (most of it the index, inferred from its size), bwa-meth ran with the `cpu_high` size only on samples of 2 million pairs, and the `index` label is an estimate that has not yet run on a whole genome. The `local` profile caps every task at the CPUs and memory of the machine, and a custom config (`-c my.config`) with `withLabel` blocks changes any of them. The needs will vary with depth and genome size, and the trace in `pipeline_info/` gives the peak memory of each task of a run.

## Reproducibility

The pipeline records what it needs to rerun a sample in its own outputs: `versions.tsv` lists every tool and version that touched the sample, `fingerprint.tsv` gives a content identity of the calls and the CRAM that does not depend on compression, and `contents.tsv` the SHA-256 of every file. Every image is pinned by digest, Nextflow's minimum version is set in the manifest, bwa runs with a fixed batch size (`-K`), so the alignment does not depend on the number of threads, and the gzip tables written by the scripts carry a fixed time stamp, so a rerun gives the same bytes. The reference folder carries its own `SHA256SUMS`, and the CRAM header names the reference by its MD5.

## Documentation

- [`docs/parameters.md`](docs/parameters.md): every parameter, its default and range.
- [`docs/outputs.md`](docs/outputs.md): every output file and its columns.
- [`docs/pipeline_notes.md`](docs/pipeline_notes.md): each module, the reasons for its options and the tool behaviours the code works around.
- [`tests/README.md`](tests/README.md): the test suites.
- [`CHANGELOG.md`](CHANGELOG.md): changes by version.

## Citation

If you use this pipeline, please cite it with the metadata in [`CITATION.cff`](CITATION.cff), together with the tools it runs: Trim Galore, bwa-meth, BWA, NVIDIA Parabricks (when used), Picard, samtools and HTSlib, MethylDackel and Nextflow.

## License

MIT, see [`LICENSE`](LICENSE). The images are distributed by their own projects under their own licences, and the Parabricks image is covered by the NVIDIA licence that its user accepts.

## Contributing

Issues and pull requests are welcome. The conventions for code, commits and tests are in [`CONTRIBUTING.md`](CONTRIBUTING.md), and everyone taking part follows the [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
