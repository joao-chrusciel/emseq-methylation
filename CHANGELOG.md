# Changelog

All notable changes to this pipeline are recorded in this file, following [Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/), and the versions follow [Semantic Versioning 2.0.0](https://semver.org/spec/v2.0.0.html). The first commit of the repository holds the core of the pipeline as it was first deployed, tagged `deployed-ff1ff93`, and the section below lists what changed from it.

## [Unreleased]

### Added

- Samplesheet input (`sample`, `fastq_1`, `fastq_2` and the optional `library` and `lane` columns), with the lanes of each sample concatenated before trimming, one results folder per sample under `results_root/run_id`, and a cohort QC table that joins the per-sample QC of the run.
- Reference step (`--step reference`), which builds the reference from a genome FASTA and the lambda and pUC19 spike-ins committed in `references/spikeins/` (each checked against its accession, length, MD5 and SHA-256), renames the genome contigs and gives them roles from an optional table, checks them against the length and MD5 of that table, and writes the FASTA, the contigs table, the `.fai` and `.dict`, the bwa-meth index and `SHA256SUMS` under `genomes_root/reference_name`.
- Executor profiles (`local`, `slurm`), container profiles (`docker`, `apptainer`, `singularity`) and six resource labels (`cpu_low`, `cpu_mid`, `cpu_high`, `index`, `memory_high`, `gpu`) capped by `resourceLimits`.
- Default images pinned by digest for every tool, recorded with their tags in `containers/versions.txt`, and a unit test that keeps the two in step.
- `calls_check_skip` parameter for the contigs that the calls gate of the QC summary leaves out, with `chrY` as default (the behaviour of the first deployment).
- Example parameter files for mouse GRCm39 (bwa-meth and Parabricks) and human GRCh38 in `parameters/`, a samplesheet template, and the GRCm39 table that renames the Ensembl sequences to UCSC names with their roles, GenBank accessions, lengths and MD5.
- Stub test data for two samples (one of them with two lanes) and a small genome for the reference step, `check_stub.py` adapted to the per-sample layout, and a GitHub Actions workflow with the unit tests, the lint, the stub runs of both steps, the Parabricks stub in the three duplicate marking modes, the stub of each example parameter file and two launches that must be refused.
- Documentation: README, `docs/pipeline_notes.md` (the reason behind each module and the tool behaviours it works around), `docs/parameters.md`, `docs/outputs.md`, `tests/README.md`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `CITATION.cff` and the MIT licence.

### Changed

- bwa-meth on CPU is the default aligner, and Parabricks `fq2bam_meth` on a GPU is used with `--aligner parabricks`.
- The pipeline moved into `src/` (`main.nf`, `nextflow.config`, `configs/`, `modules/`, `sub_workflows/`, `bin/`), following the layout of `nanopore-microbiome`.
- The manifest requires Nextflow 26.10.7 or newer, in place of the exact 25.04.4 of the first deployment.
- The `gpu` label asks for 60 GB of memory instead of 36 GB, since the bwa process of Parabricks held about 46 GiB on a mouse sample in the first deployment.
- The stub of the Parabricks task skips the `pbrun --dry-run` check, and says so in its log, when `pbrun` is not on the path.
- `make_toy_reference.py` reads the spike-ins from `references/spikeins/` instead of a built reference, so the end-to-end test needs only the repository.

### Removed

- The single-sample parameters (reads, library and sample name), replaced by the samplesheet.
- The `executor_cpus` and `executor_memory_gb` parameters, replaced by the resource labels and `resourceLimits`.
- The fixed list of contigs skipped by the calls gate inside `qc_summary.py`, replaced by `--calls-skip`.

### Fixed

- The scripts in `src/bin` and `tests/e2e` were committed without the executable mode, so Nextflow could not run them from `bin/`.
