# Parameter reference

Every parameter of the pipeline is listed here with its default, the values it accepts and what it changes, grouped by the step that reads it. Parameters are flat, so they can be given on the command line (`--aligner parabricks`), in a parameter file (`-params-file parameters/mouse_grcm39/processing.yaml`) or in a config, and the command line wins over the file, which wins over the config. A key that is not listed here stops the run before any task starts.

## Table of contents

1. [Step and folders](#step-and-folders)
1. [Reference step](#reference-step)
1. [Processing inputs](#processing-inputs)
1. [Trimming](#trimming)
1. [Alignment](#alignment)
1. [Fragment filter](#fragment-filter)
1. [Duplicate marking](#duplicate-marking)
1. [Methylation calls and QC](#methylation-calls-and-qc)
1. [Images](#images)
1. [Cluster](#cluster)
1. [Example parameter files](#example-parameter-files)

## Step and folders

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `step` | `processing` | `reference`, `processing` | which step runs |
| `genomes_root` | `genomes/` in the repository | folder | where the reference step writes `<reference_name>/`, and where the processing step looks for it |
| `reference_name` | | letters, digits, `_`, `.`, `-` | name of the reference folder and of its FASTA (`<reference_name>.fa`) |
| `results_root` | `results/` in the repository | folder | where the processing step writes `<run_id>/` |
| `run_id` | | letters, digits, `_`, `.`, `-` | name of the run folder, which holds one folder per sample |
| `publish_mode` | `copy` (`link` in the `slurm` profile) | `copy`, `link`, `symlink` | how outputs leave the work folder; `link` costs no space but needs the work folder and the results on the same file system, and `symlink` breaks when the work folder is cleaned |

## Reference step

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `genome_fasta` | | file, plain or gzip | the genome, for example Ensembl's `primary_assembly` FASTA |
| `genome_contigs` | | TSV file | optional table that renames the genome's sequences and gives their roles (`source_name`, `name`, `role`, and the optional `accession`, `length` and `md5`, which are checked); see [`pipeline_notes.md`](pipeline_notes.md#reference) |
| `spikeins` | `phage_lambda,plasmid_puc19c` | names of files in `references/spikeins/`, separated by commas | spike-ins appended after the genome; the spike-in metrics of the processing step read `phage_lambda` and `plasmid_puc19c` |

## Processing inputs

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `samplesheet` | | CSV file | `sample,fastq_1,fastq_2` with the optional `library` and `lane`; see the README |
| `reference_fasta` | `<genomes_root>/<reference_name>/<reference_name>.fa` | file ending in `.fa` | the reference FASTA, which needs `<fasta>.fai` and `<name>.contigs.tsv` beside it |
| `bwameth_index_dir` | `<genomes_root>/<reference_name>/BwamethIndex` | folder | the bwa-meth index, which holds a copy of the FASTA of the same size and the six `.bwameth.c2t` files |
| `label` | `emseq` | letters and digits | second part of every output name (`<sample>.<label>.*`) |
| `start_from` | `raw` | `raw`, `trimmed` | `trimmed` takes the samplesheet's FASTQ as already trimmed, for alignment-only runs |
| `stop_after` | `none` | `trim`, `align`, `none` | `trim` and `align` publish the trimmed reads or the aligned BAM and stop, for the [GPU and CPU comparison](pipeline_notes.md#gpu-cpu-comparison) |

## Trimming

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `trim_quality` | `20` | 0 to 60 | Phred quality for trimming the 3' ends |
| `trim_length` | `20` | 1 or more | pairs with a read shorter than this after trimming are removed |
| `trim_clip_r2` | `15` | 0 or more | bases removed from the 5' end of read 2 (the poly(C) tail of the library) |
| `trim_three_prime_clip_r1` | `10` | 0 or more | bases removed from the 3' end of read 1 |
| `trim_adapter` | `auto` | `auto`, `illumina` | adapter detection, or the Illumina adapter for all samples |
| `trim_poly_g` | `auto` | `auto`, `force`, `off` | poly-G trimming chosen per sample, forced or off |
| `trim_cores` | `16` | 1 or more | Trim Galore's `--cores` |
| `trim_compression` | `6` | 1 to 9 | gzip level of the trimmed FASTQ |
| `trim_fastqc` | `false` | `true`, `false` | runs FastQC on the trimmed reads; the pinned image has no FastQC, so `true` needs another image |

## Alignment

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `aligner` | `bwameth` | `bwameth`, `parabricks` | bwa-meth on CPU, or Parabricks `fq2bam_meth` on one GPU |
| `bwa_unpaired_penalty` | `17` | 0 or more | bwa's `-U`; 17 is bwa's own default, where bwa-meth and Parabricks use 100 |
| `bwa_batch_bases` | `10000000` | 1 or more | bwa's `-K`, which makes the output independent of the number of threads |
| `pb_memory_limit_gb` | `24` | 1 or more, below the task's memory | Parabricks `--memory-limit` |
| `pb_primary_cpus` | `16` | 1 or more, up to the task's CPUs | Parabricks `--bwa-primary-cpus` |
| `pb_low_memory` | `true` | `true`, `false` | Parabricks `--low-memory` |
| `pb_monitor_usage` | `false` | `true`, `false` | Parabricks `--monitor-usage`, which writes resource use into its log |

## Fragment filter

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `filter_enabled` | `true` | `true`, `false` | removes chimeric and dark-read fragments; `false` still counts the candidates |
| `filter_xs_over_as` | `0` | 0 or more | a fragment is removed when XS − AS of a primary record is above this |
| `filter_dark_min_g_fraction` | `0.90` | above 0, up to 1 | a read 2 with at least this share of G is dark |
| `filter_dark_min_leading_g` | `10` | 1 or more | a read 2 that starts with at least this many G is dark |
| `keep_removed` | `true` | `true`, `false` | keeps the removed fragments as `<prefix>.removed.cram` |

## Duplicate marking

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `markdup` | `picard` | `picard`, `parabricks`, `both` | Picard on the filtered BAM, Parabricks' flags from the alignment, or both with a comparison table; `parabricks` and `both` need `aligner parabricks` |
| `optical_pixel_distance` | `2500` | 0 or more | optical duplicate distance of Picard and Parabricks; 2500 is the value for patterned flow cells, and it changes the metrics only |

## Methylation calls and QC

| Parameter | Default | Values | Meaning |
|---|---|---|---|
| `md_min_mapq` | `10` | 0 or more | MethylDackel `-q` |
| `md_min_phred` | `5` | 1 or more | MethylDackel `-p` |
| `md_max_insert` | `2000` | 1 or more | MethylDackel `--maxInsertSize` |
| `md_nOT`, `md_nOB` | empty | empty, or four integers `A,B,C,D` | bases left out at each read end on the original top and bottom strands; see [read ends](pipeline_notes.md#read-ends) for which end each integer removes |
| `md_threads` | `12` | 1 or more | MethylDackel `-@` |
| `calls_check_skip` | `chrY` | contig names separated by commas, or empty | contigs left out of the per-contig calls gate of `QC_SUMMARY` |

## Images

Each `container_*` parameter names an image by digest, and the defaults are listed with their tags in [`containers/versions.txt`](../containers/versions.txt). A local image file (`.sif`) may replace any of them, for example on a cluster without internet.

| Parameter | Image |
|---|---|
| `container_trimgalore` | Trim Galore 2.3.0 |
| `container_bwameth` | bwa-meth 0.2.10, with bwa 0.7.19 and samtools 1.24 |
| `container_tools` | the Python scripts (the bwa-meth image) |
| `container_parabricks` | NVIDIA Parabricks 4.8.0-1 |
| `container_picard` | Picard 3.4.0 |
| `container_samtools` | samtools 1.22.1 |
| `container_methyldackel` | MethylDackel 0.6.2 |

## Cluster

| Parameter | Default | Meaning |
|---|---|---|
| `slurm_queue` | | Slurm partition of every task (profile `slurm`) |
| `slurm_options` | | extra `sbatch` options of every task, for example `--account=lab` |
| `slurm_gpu_queue` | `slurm_queue` | partition of the Parabricks task |
| `slurm_gpu_options` | | extra options of the Parabricks task, for example `--gres=gpu:1` |

## Example parameter files

| File | Use |
|---|---|
| `parameters/mouse_grcm39/reference.yaml` | GRCm39 from Ensembl with UCSC names, lambda and pUC19 |
| `parameters/mouse_grcm39/processing.yaml` | mouse processing with bwa-meth and Picard |
| `parameters/mouse_grcm39/processing_parabricks.yaml` | mouse processing with Parabricks and Picard |
| `parameters/human_grch38/reference.yaml` | GRCh38 from Ensembl with Ensembl names, lambda and pUC19 |
| `parameters/human_grch38/processing.yaml` | human processing with bwa-meth and Picard, with `Y` left out of the calls gate |

The files hold the method, and the paths of a run (`genome_fasta`, `genomes_root`, `samplesheet`, `run_id`, `results_root`) go on the command line, so one file serves every run of the same kind.
