# Pipeline notes

These notes describe each module of the pipeline, the reason for each option that departs from the defaults of its tool, and the tool behaviours that the code works around. Code files carry no comments, so the reasons live here, and each script points to its section.

## Contents

1. [Data flow](#data-flow)
1. [Parameters and validation](#parameters)
1. [Containers and task environment](#containers)
1. [Trimming](#trim)
1. [GPU alignment](#align-gpu)
1. [CPU alignment](#align-cpu)
1. [Fragment filter](#read-filter)
1. [Duplicate marking](#markdup)
1. [Methylation calls](#methyldackel)
1. [Which end each `--nOT` and `--nOB` integer removes](#read-ends)
1. [M-bias](#mbias)
1. [CRAM](#cram)
1. [Process pools](#pools)
1. [QC and integrity gates](#qc)
1. [Package](#package)
1. [Reference](#reference)
1. [GPU and CPU comparison](#gpu-cpu-comparison)
1. [Tool behaviour that the code works around](#tool-behaviour)
1. [Verified options](#verified-options)

<a id="data-flow"></a>
## Data flow

Each sample of the samplesheet runs through its own branch of the processing step, with the inputs of every process joined by the sample's metadata, which keeps the files of two samples from ever meeting in one task. Trimmed reads, the aligned BAM, the filtered BAM, the Picard BAM and the drop list stay in the work folder, and only package files are published. Every package file starts with `<sample>.<label>.` (for example `S01.emseq.cram`), and every intermediate file starts with `<sample>.` or has a generic name, so one publish pattern (`*.<label>.*`) separates the two.

The aligned BAM feeds the filter, the duplicate comparison and the pre-filter flagstat. The final BAM (the Picard output, or the filtered BAM in mode `parabricks`) feeds the calls, the M-bias, the CRAM, the CRAM check and the BAM QC. `PACKAGE_MANIFEST` waits for every package file of its sample, and `COHORT_QC` waits for the QC summary of every sample.

<a id="parameters"></a>
## Parameters and validation

`main.nf` checks every parameter before any task is created, and stops with a `STOP` message on a key that is not a declared parameter (a typo would otherwise fall back to a default without notice), a value outside its set or range, a missing input file, an index folder without `<fasta name>` of the same size and the six `.bwameth.c2t` files, a missing `.fai` or `<name>.contigs.tsv` beside the FASTA, `start_from trimmed` without `stop_after align`, and `markdup parabricks` or `both` with `aligner bwameth`, which has no Parabricks duplicate flags to keep or compare. The samplesheet is read in `main.nf` as well, so a bad row stops the launch with its line number.

A new launch never publishes into the folder of a sample that already exists under `results_root/run_id`, and the reference step never writes over a reference that already has its FASTA. Outside `-resume`, `publishDir` would otherwise replace the files of a finished sample, even read-only ones. The guard looks at the sample folders and not at the run folder, because Nextflow creates the trace file in `pipeline_info/` before the script runs.

<a id="containers"></a>
## Containers and task environment

Every process runs in a public image pinned by digest (`container_*` parameters, listed with their tags in `containers/versions.txt`, and a unit test keeps the two in step). The images are the biocontainers builds of the bioconda packages, and Parabricks comes from NVIDIA's registry. The Python scripts run in the bwa-meth image (`container_tools`), which has Python and samtools 1.24, so no image is built for this pipeline. The reference is the digest without the tag (`repository@sha256:…`), a form that Docker, Apptainer and Singularity all accept.

The task environment sets `PYTHONDONTWRITEBYTECODE=1`, so that importing `bin/emseq_sam.py` never writes `__pycache__` into the code tree, and sets `REF_PATH` and `REF_CACHE` to paths that do not exist, so that no samtools in any image fetches a CRAM reference from the network. htslib looks for a CRAM reference in the `-T` file, then `REF_CACHE`, then `REF_PATH`, then the local file named by `UR`, and versions 1.21 and earlier fell back to the EBI reference server when `REF_PATH` was unset (samtools manual, "Reference sequences"). Our images run samtools 1.22.1 and 1.24, but the Parabricks image ships an older one.

The GPU option of each engine (`--gpus all` for Docker, `--nv` for Apptainer and Singularity) is set on the `gpu` label by the engine profile, and Apptainer and Singularity pass `CUDA_VISIBLE_DEVICES` into the container, so a GPU chosen by the scheduler is the one Parabricks sees.

<a id="trim"></a>
## Trimming

Trim Galore 2.3.0 is a Rust rewrite that does not call cutadapt (the "This is cutadapt 4.0 (compatible…)" line of its text report is a label for MultiQC), and its options are case-sensitive (`--clip_R2` and `--three_prime_clip_R1`, not the lower-case forms).

- **`--clip_R2 15`:** the 5' end of read 2 carries the poly(C) tail of the library kit, up to cycles 13 to 15 in the libraries this pipeline was written for. The value is a parameter (`trim_clip_r2`), and the M-bias of a pilot sample is the place to check it.
- **`--three_prime_clip_R1 10`:** a fixed clip chosen for the same libraries (`trim_three_prime_clip_r1`). There is no fixed clip at the 5' end of read 1 or the 3' end of read 2, and a clip of 0 leaves the option out, so the report records `null` and not 0.
- **Adapter and poly-G:** automatic by default (`trim_adapter auto`, `trim_poly_g auto`), which makes Trim Galore inspect the first 2,000 reads of each input. The outcome can therefore differ between samples, and `QC_SUMMARY` records the poly-G setting, the reads poly-G trimmed and the adapter of each report as INFO rows. `force` and `off` fix the choice for all samples.
- **`--compression 6`:** instead of the default 1, which the help describes as giving files 75% larger, because the trimmed FASTQs are the largest intermediate of a run.
- **Names:** the reports are named after the input files and are renamed to `<prefix>.R{1,2}.trimming_report.{txt,json}`, and the console output, which holds the auto-detection lines, is kept as `<prefix>.trim_galore.log`.
- **FastQC:** `trim_fastqc true` passes `--fastqc`, but the pinned image has no FastQC executable, so this option needs an image that has it. Whether Trim Galore 2.3.0 runs FastQC on its own was not checked.

With poly-G trimming on, off or forced, the 5' end of read 2 lost exactly the 15 clipped bases on synthetic reads that started with 15 C, 25 C or no C, so poly-C head trimming did not stack on the fixed clip there. Why it did not act is not known, so the result is not a guarantee for real reads, and the R2 values of `trim_r2_poly_g_*` in `qc_summary.tsv` are the place to look for an extra cut, which would shift the positions of the M-bias and the base 1 of the leading-G rule.

<a id="align-gpu"></a>
## GPU alignment

Parabricks `fq2bam_meth` 4.8.0-1 is the GPU implementation of bwa-meth (bwa mem on the in-silico converted reference built by `bwameth.py index`).

- **`--ref BwamethIndex/<name>.fa`:** the index folder is staged as a link, and Parabricks resolves it and finds `<name>.fa.bwameth.c2t` beside the FASTA, so the index does not have to be copied into the task.
- **Read group:** `--in-fq R1 R2 '@RG\tID:<sample>\tSM:<sample>\tLB:<library>\tPL:ILLUMINA\tPU:<sample>'`, because Parabricks refuses a read group without `PU`. The CPU aligner gets the same string, so the two outputs can be compared.
- **`--bwa-options '-U 17 -K 10000000'`:** see [CPU alignment](#align-cpu). Parabricks prints a warning when `-U` differs from its default, and the task stops if the line is missing (skipped only for `-U 100`), although the line does not show the value. The proof that `-U 17` acts is behavioural, in the [GPU and CPU comparison](#gpu-cpu-comparison).
- **Duplicates:** `--no-markdups` in mode `picard`, and in modes `parabricks` and `both` Parabricks marks duplicates and writes `--out-duplicate-metrics` with `--optical-duplicate-pixel-distance`.
- **Memory:** `--memory-limit` (`pb_memory_limit_gb`, 24) replaces the default of 70% of the node's RAM, and the task stops if the limit is not below its own memory. The help says the limit applies during sorting, so the alignment phase has no ceiling of its own: on a mouse sample, the bwa process of Parabricks held about 46 GiB within its first minute and stayed at that level over the first 20 million pairs, which is why the `gpu` label asks for 60 GB. `--low-memory` is on by default (`pb_low_memory`).
- **Others:** `--bwa-primary-cpus 16` (the `auto` value for one GPU, set explicitly), `--num-gpus 1`, `--tmp-dir` inside the task folder and `--x3`, which prints the full bwa command into the log. `--gpusort`, `--gpuwrite`, `--do-not-penalize-chimeras` and `--set-as-failed` are not used, which keeps bwa-meth's default behaviour.

The stub of this process runs the real `pbrun fq2bam_meth` with the run's arguments and `--dry-run`, which passes without a GPU, so the argument set is checked on every stub run inside the Parabricks image. Where `pbrun` is not on the path (a stub run with no image, as in CI), the stub writes that the dry run was skipped.

<a id="align-cpu"></a>
## CPU alignment

bwa-meth 0.2.10 appends extra bwa options after its own `-T 40 -B 2 -L 10 -CM -U 100 -p -R … -t N`, and bwa keeps the last value of a repeated option, so the pipeline's options win. They must be glued (`-U17 -K10000000`), because the spaced form breaks bwa-meth's argument parser, and the task checks that the `running:` line of the log carries them.

- **`-U 17`:** bwa's own default penalty for an unpaired alignment. bwa-meth and Parabricks use 100, which makes bwa keep a mate beside its partner even when the mate fits better elsewhere, and that is one of the two artefacts the [fragment filter](#read-filter) removes.
- **`-K 10000000`:** fixes the number of bases bwa reads per batch, so the output does not depend on the number of threads.
- **`BWA_METH_SKIP_TIME_CHECKS=1`:** skips bwa-meth's check that the index is newer than the FASTA, which a copied reference can fail. It still checks that the index files exist.

<a id="read-filter"></a>
## Fragment filter

The filter removes a fragment, meaning every record with its read name (secondary and supplementary records included), when one of its primary records meets either condition:

- **(a) XS − AS > `filter_xs_over_as`:** the default 0 means XS > AS, and ties are kept. AS is the score of the alignment that bwa reports and XS the score of the best other one, so XS above AS marks a mate that bwa placed next to its partner, because of the pairing score, although it fits better elsewhere. A record without AS or XS, or an unmapped record, cannot trigger the rule. Because a missing tag would switch the rule off without notice, the scan counts mapped primary records without AS, without XS and without YD (`mapped_primary_missing_{as,xs,yd}`), and `QC_SUMMARY` stops the run when any mapped primary record lacks AS or XS. YD is reported and not gated, because the filter does not read it.
- **(b) read 2 is dark:** in sequencing orientation, at least `filter_dark_min_g_fraction` (0.90) of its bases are G, or it starts with at least `filter_dark_min_leading_g` (10) G. On two-colour instruments (NovaSeq, NextSeq) a cycle with no signal is called as a high-quality G, so a read 2 that lost its signal reads as G, and after conversion it aligns to C-poor, G-rich places where it adds false calls. The run is measured on the trimmed read, whose base 1 is cycle 16 after `--clip_R2 15`, soft-clipped bases count because SEQ holds them, and the share uses exact fractions, so 90 G in 100 bases is dark at 0.90.

Orientation: for a mapped reverse record (flag 0x10) SEQ is the reverse complement of the read, so the G share of the read is the C share of SEQ, and the leading G run of the read is the trailing C run of SEQ. Unmapped records are the exception, because bwa copies the mate's strand into an unmapped read (flag 0x10) and bwa-meth 0.2.10 then writes the original read without reverse-complementing it: in the end-to-end test, 179 of the 400 all-G read 2 records came out as flag 181 (unmapped, 0x10 set) with SEQ still all G. An unmapped read 2 is therefore tested in both orientations. These fragments give no calls either way, because MethylDackel skips pairs with one unmapped mate, but the rule is about the fragment and they are removed.

Implementation:

- **Pass 1 (`fragment_filter.py scan`):** `samtools view -F 0x900 --keep-tag AS,XS,YD` per contig, in parallel over the task's CPUs (see [pools](#pools)). Every record of a coordinate-sorted, indexed BAM belongs to one contig region, or to `*` for unplaced unmapped records. The scan refuses secondary or supplementary records, records without SEQ, unpaired records, and unequal read 1 and read 2 counts, and writes the read names to drop, a gzip table of reasons per fragment (with mtime 0, so reruns give identical bytes) and the counts. Memory grows with the dropped set only.
- **Pass 2:** `samtools view -b -N ^drop -U removed.bam --save-counts` writes the kept and the removed records in input order (an empty drop list keeps every record). In mode `both` it also clears 0x400, so Picard starts from clean flags.
- **Verify:** `fragment_filter.py verify` requires removed primary records = 2 × dropped fragments, records processed by pass 2 = the idxstats total of the aligned BAM, and accepted + rejected = processed. `QC_SUMMARY` adds scan primary records = aligned primary records.
- **`filter_enabled false`:** keeps the code path, so the scan still counts the candidates (`candidate_fragments`), but the drop list is empty and `dropped_fragments` is 0.

The thresholds are parameters, and the defaults are the values chosen for the libraries this pipeline was written for. They should be checked on a pilot of each new kind of library, with the counts in `filter_counts.tsv` and the reasons in `drop_reasons.tsv.gz`.

<a id="markdup"></a>
## Duplicate marking

Picard 3.4.0 `MarkDuplicates` runs on the filtered BAM with `--REMOVE_DUPLICATES false`, `--VALIDATION_STRINGENCY LENIENT` and `--PROGRAM_RECORD_ID null`, reads the sort order from the header, and uses `--OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500`, the value the Picard help recommends for patterned flow cells (the default is 100). The optical distance only splits duplicates into optical and PCR ones in the metrics and, through it, changes `ESTIMATED_LIBRARY_SIZE`. It does not change which records get 0x400, so it changes no call. The Picard log is kept (`markdup.log`), because its warnings are the only record of how read names were parsed for optical duplicates.

Picard runs after the filter because duplicate marking chooses one representative per duplicate set, and marking before the filter (mode `parabricks`) can leave a set whose representative was removed, with its duplicates still flagged. The case is not rare in EM-seq on two-colour instruments: Picard and Parabricks choose the representative by the sum of base qualities by default, and a dark read 2 is made of high-quality G, so it can win the choice and then be removed by the filter.

Mode `both` measures the difference: Parabricks marks in the aligned BAM, the filter clears the flags, Picard marks again, and `dup_compare.py` reads the primary records of the aligned BAM (minus the dropped names) and of the Picard BAM in lockstep, per contig, requiring the same read name, read number, contig and position on every line. It reports the 2 × 2 table and the agreement over all primary records, over mapped primary records and over the records that MethylDackel reads (mapped with a mapped mate, proper pair, not QC-fail, MAPQ ≥ `md_min_mapq`: `agreement_used_primary`), the Jaccard index among records flagged by either tool, and `pb_only_with_removed_representative_approx` (Parabricks-only duplicates whose set had its representative removed by the filter). That last count approximates the set by one end's key (contig, unclipped 5' position, strand, mate contig, mate position and mate strand), because the mate's CIGAR is not on the record, so it is a diagnostic count and not an exact reconstruction of Parabricks' sets.

Mode `parabricks` keeps the filtered BAM with Parabricks' flags as the final BAM, with no Picard and no `SAMTOOLS_INDEX` (the filter indexes its output), and its package has `pb_duplicate_metrics.txt` and neither `markdup_metrics.txt` nor `dup_compare.tsv`.

<a id="methyldackel"></a>
## Methylation calls

MethylDackel 0.6.2 runs `extract -q 10 -p 5 --maxInsertSize 2000 --CHG --CHH` with the default `-F 0xF00`, which already skips secondary, QC-fail, duplicate and supplementary records, singletons and discordant pairs. `--nOT` and `--nOB` are passed only when set (`md_nOT`, `md_nOB`), and their values should come from the M-bias of a pilot.

No uncompressed bedGraph touches the disk, since the CHH file of a whole-genome sample is tens of GB. Each `<sample>_<context>.bedGraph` is a FIFO read by `tee`, which feeds `bgzip -l 6`, `sha256sum` and `wc -l`. The shell opens the write end of every FIFO before MethylDackel starts and closes it after MethylDackel exits, because a MethylDackel that failed before opening an output would otherwise leave its reader blocked for ever. The SHA-256 and line count of each uncompressed stream go into the fingerprint, and the end-to-end check recomputes them from the decompressed files.

MethylDackel 0.6.2 exits 0 when it cannot open the FASTA and writes bedGraphs with only the track line, so its exit code is not trusted alone: the task also stops on `Couldn't`, `[E::` or `rror` in its standard error, on a bedGraph with no line after the header, and on a `bgzip -t` failure. The output is BGZF, which `zcat` and R's `gzfile` read like gzip.

<a id="read-ends"></a>
### Which end each `--nOT` and `--nOB` integer removes

The 0.6.2 help says that the `--OT` integers are "a 1-based position on a read" and that `--nOT` excludes "INT bases from a given end", without saying which end of a reverse read is its start. The wrong reading would cut the 3' end of read 2 where the 5' end was meant, so the direction was measured on a synthetic contig with a CpG every 3 bases and directional pairs in four windows (OT and OB, each with and without 8 soft-clipped bases at the 5' end of read 2), running MethylDackel with 20 at each of the four integers in turn (`tests/e2e/md_read_ends.py`). The result was the same with and without soft clip:

| Integer of `A,B,C,D` | `--nOT` (original top: read 1 forward, read 2 reverse) | `--nOB` (original bottom: read 1 reverse, read 2 forward) |
|---|---|---|
| A | read 1, 5' end (genome left) | read 1, 3' end (genome left) |
| B | read 1, 3' end (genome right) | read 1, 5' end (genome right) |
| C | read 2, 3' end (genome left) | read 2, 5' end (genome left) |
| D | read 2, 5' end (genome right) | read 2, 3' end (genome right) |

In other words, the first integer of each read is its leftmost end on the genome and the second its rightmost, whatever the strand, and "start" in the help is not the 5' end of a reverse read. To exclude the 5' end of read 2, for example, the setting is `--nOT 0,0,0,X --nOB 0,0,X,0`, not the same four numbers on both strands. Soft-clipped bases count: with 8 soft-clipped bases at the 5' end of read 2, an integer of 20 at that end removed calls from only 10 to 13 aligned bases. The M-bias table gives methylation by position along the read in the direction of the genome's plus strand, so its first position is the read's genome-left end, the same end the integers count from.

<a id="mbias"></a>
## M-bias

`MethylDackel mbias --txt` runs three times, once per context (`--noCpG --CHG` and `--noCpG --CHH` for the non-CpG ones), because a single run sums the contexts it is given. No inclusion bounds are applied, so the bias is measured at every position. Each table must have rows for OT and OB, read 1 and read 2, the OT and OB SVGs are kept, and the logs must have no `Couldn't` or `[E::` line (mbias segfaults on a missing FASTA). In `mbias`, `--nOT` means inclusion bounds counted from the end of the read, unlike `extract`, so the pipeline does not pass it there.

<a id="cram"></a>
## CRAM

The final BAM and the BAM of removed fragments are written as CRAM 3.1 (`samtools view -C -T <fasta> --write-index`, all tags kept), and the task stops if `htsfile` does not report version 3.1. The CRAM is the only alignment archive of a sample, and decoding it needs the exact reference FASTA, which the `M5` of each `@SQ` line identifies. `-T` gets the resolved path of the staged FASTA, so the `UR` tag names the reference folder and not the task's work folder, and the task stops if any `UR` still names the work folder.

A CRAM round trip reorders optional tags (MD and NM come back at the end), so a byte comparison of SAM text fails although nothing was lost. `cram_compare.py` reads both files with `samtools view --no-PG`, per contig in parallel and in lockstep, and requires the 11 fixed fields and the sorted tag set to be equal on every record. It also requires the same `@RG` lines, `@HD` sort order and `@SQ` names and lengths (CRAM adds `M5` and `UR`), the same contigs with records, and record counts equal to the idxstats totals. It writes a SHA-256 of the canonical record stream of each file, equal digests are the proof, and the CRAM digest goes into the fingerprint.

The unplaced unmapped records (region `*`) of a CRAM are not read through its index, because a region query of `*` on a CRAM index with several such containers returns only the records of the last one (seen with samtools and htslib 1.22.1 and 1.24 on a whole-genome mouse CRAM, where the BAM's `*` returned all records). `cram_compare.py` therefore reads the BAM's `*` through its index and the CRAM's with one pass over the whole file and the filter `-e 'rname=="*"'`, and a unit test makes a fake samtools reproduce the behaviour.

<a id="pools"></a>
## Process pools

`fragment_filter.py scan`, `cram_compare.py` and `dup_compare.py` split their work by contig and run the contigs in worker processes through one helper, `ordered_map` in `bin/emseq_sam.py`: a `concurrent.futures.ProcessPoolExecutor` with `max(1, threads)` workers and the fork start method, whose results come back in the order of the contigs.

- **Why fork:** a `forkserver` or `spawn` pool (the default of `multiprocessing` from Python 3.14) creates its locks as named POSIX semaphores in `/dev/shm`, and each worker opens them by name when it starts. If a name is removed by anything else, the worker dies at start, and `multiprocessing.Pool` starts another one without end. With fork, CPython removes the name right after it creates the semaphore and the workers inherit it, so nothing is left in `/dev/shm` to be removed.
- **Why no fork after a thread:** a fork of a process that runs other threads can deadlock the child. With fork, the executor starts all its workers at the first `submit`, before its manager thread, and the scripts start no thread of their own (samtools runs through `subprocess`).
- **A worker that dies:** the pool never starts a new worker, so a dead worker makes every pending contig fail, and `ordered_map` turns that into a `STOP` line with the exit codes of the workers (a negative code is the signal that ended one). No output is written, because each script writes its files only after the last contig.
- **A parent that dies:** fork workers wait for their next task without looking at their parent, so a parent killed at once (SIGKILL or the kernel's out-of-memory killer) would leave them waiting for ever. The pool's initializer therefore sets `prctl(PR_SET_PDEATHSIG, SIGKILL)` in each worker and then checks that the parent is still the one that forked it, so the kernel ends the workers with their parent. A parent stopped with SIGSTOP is not dead, so its workers wait until it is killed or continued.
- **A contig that fails:** the exception reaches the parent in contig order, and `ordered_map` stops the other workers instead of waiting for the contigs still running.

The tests are in `tests/unit/test_emseq_parallel.py`, including a parent killed while its workers run and the race between the fork and the `prctl` call.

<a id="qc"></a>
## QC and integrity gates

`BAM_QC` writes the flagstat of the aligned and of the final BAM, and the samtools stats and idxstats of the final BAM. `SPIKEIN_QC` reports, without any threshold, the lambda conversion (1 − M/(M+U), lambda being unmethylated) in each context, the pUC19 CpG methylation (pUC19 being CpG-methylated) and CH conversion, the share of mapped records on each spike-in, and the line and call counts of each contig. Thresholds on these numbers belong to each study.

`QC_SUMMARY` checks integrity, not quality, and stops the run on any failure:

- **trim:** the R1 and R2 reports agree on pair validation, each report's reads written equals the pairs kept, and the clips applied are the ones the run asked for.
- **aligned:** aligned primary records = 2 × pairs written, and read 1 = read 2.
- **filter:** the scan saw every primary record and pass 2 every record, and every mapped primary record carries AS and XS.
- **final:** final primary = aligned primary − removed primary, and final total = aligned total − rejected records.
- **cram:** every CRAM check passed.
- **calls:** CpG calls on every contig of role `assembled-molecule` or `spike-in` that has mapped reads in the final BAM, calls in each context, and no call on a contig outside the reference.

The contigs in `calls_check_skip` (chrY by default) are left out of the per-contig gate, because an XX sample puts only a few ambiguous reads on chrY and may have none above `md_min_mapq`, which would stop a sound run. With Ensembl names the same contig is `Y`, as in the human example.

<a id="package"></a>
## Package

Each process names its package files `<prefix>.*` (`<sample>.<label>`) and both emits and publishes them (`failOnError: true`). `PACKAGE_MANIFEST` receives every emitted package file of its sample and requires the set of names to equal exactly the set expected for the run mode (aligner, markdup, `keep_removed` and `trim_fastqc`, in `expected_files()` of `bin/package_manifest.py`). It then writes `versions.tsv` (every process, tool and version), `fingerprint.tsv` (a content identity that does not depend on compression: the uncompressed SHA-256 and lines of each bedGraph, the canonical SHA-256 and record count of each CRAM, the filter counts) and `contents.tsv` (name, bytes, SHA-256 and kind of every package file, versions and fingerprint included, but not itself).

`pipeline_info/` holds `trace_<stamp>.tsv`, `report_<stamp>.html` and `timeline_<stamp>.html` with the launch time in the name, because the files are written with `overwrite = false` and a resumed launch would otherwise fail on the existing files.

<a id="reference"></a>
## Reference

The reference step builds the FASTA that the processing step aligns to, so that its contents are checked once and recorded. `build_reference.py build` reads the genome FASTA (plain or gzip) once. With a contigs table (`genome_contigs`: `source_name`, `name`, `role`, and the optional `accession`, `length` and `md5`), every sequence of the genome must be listed there, and the table may not list sequences the genome lacks. Each sequence is written under its new name with its role, after its length and MD5 are compared with the table when the table gives them. Without a table, the names are kept and the role comes from Ensembl headers (`dna:chromosome` is an `assembled-molecule`, anything else is `unknown`, because the header cannot tell an unlocalized scaffold from an unplaced one).

The spike-ins are appended after the genome. Each file in `references/spikeins/` holds one sequence with the header `>name accession`, and `spikeins.tsv` gives its accession, length, MD5 and SHA-256 of the upper-case sequence, all of which must match. The two committed spike-ins are the controls of the NEB EM-seq kit: unmethylated phage lambda (`phage_lambda`, GenBank J02459.1, 48,502 bp) and CpG-methylated pUC19 (`plasmid_puc19c`, GenBank L09137.2, 2,686 bp). The names are those of NEB's FASTA of methylation controls, and the sequences are identical to the GenBank records, compared by MD5 and SHA-256. L09137.2 ("Cloning vector pUC19c") is the reverse complement of the pUC19 record M77789.2 with another origin, and it is kept in its own orientation, as linear, as in GenBank and in NEB's file.

The contigs table written for the reference has the columns `name`, `length`, `md5`, `sha512t24u` (the GA4GH refget digest), `accession`, `role`, `source_name` and `source_file`, and `QC_SUMMARY` reads its roles. `samtools faidx` and `samtools dict` then index the FASTA, and `build_reference.py verify` requires both indexes to list the contigs of the table in order with their lengths, and every `M5` of the `.dict` to equal the table's MD5 (samtools computes it on the upper-case sequence, as the table does). `bwameth.py index` builds the converted index from a copy of the FASTA inside `BwamethIndex/`, and `SHA256SUMS` lists every file of the reference folder with the tool versions.

The mouse example renames the 61 sequences of Ensembl's GRCm39 primary assembly to UCSC names with the table in `references/genome_contigs/GRCm39_ensembl_to_ucsc.tsv`, which also gives their roles from the NCBI assembly report, their GenBank accessions, lengths and MD5. The Ensembl file of release 116 is 806,418,890 bytes.

<a id="gpu-cpu-comparison"></a>
## GPU and CPU comparison

Before Parabricks replaces bwa-meth for a kind of library, the two can be compared on a subsample. `stop_after trim` publishes the trimmed pairs to `<sample>/trimmed/`, and `start_from trimmed` with `stop_after align` aligns them with either aligner and publishes `<sample>/aligned/`. The arms run with the same read group and `-U 17 -K 10000000`, and a third CPU arm runs with `-U 100`.

`compare_alignments.py merge` reads the primary records of the three BAMs, sorted by read name (`samtools sort -N`), and compares read 1 with read 1 and read 2 with read 2: position and strand, CIGAR, MAPQ and the flag bits 0x2, 0x8, 0x10 and 0x200, the values of AS, XS and YD when both records are mapped, and the fragment filter's decision taken on each aligner's records, because that decision, not the position, is what changes the calls. The `-U 100` arm is part of the verdict because the share at the same position cannot by itself tell `-U 17` from `-U 100` when `-U` moves only about 1.5% of the records (as on a mouse sample): on the records whose position or 0x2 differs between the two CPU arms, the GPU arm must follow `-U 17`.

The verdict is PASS when at least `--min-same-position` (0.99) of the compared records are at the same position, the read-name sets of the three BAMs are identical, every checked SEQ matches, every mapped primary record of the GPU and CPU arms carries AS and XS, and the `-U` check passes. The script sets no default minimum for the `-U` check, so without `--min-u17-agreement` that check, and the verdict, are OPEN. On a mouse sample of 2 million pairs, position, CIGAR, MAPQ and flags agreed on all primary records, AS, XS and YD on all records mapped in both runs, and the GPU followed `-U 17` on every `-U`-sensitive record. The one field that differed in a full-record comparison was the `MQ` tag, which bwa-meth writes and Parabricks does not, and which no step of the pipeline reads.

<a id="tool-behaviour"></a>
## Tool behaviour that the code works around

- MethylDackel 0.6.2 exits 0 when it cannot open the FASTA, and `mbias` segfaults in the same case: outputs and standard error are checked.
- A CRAM round trip reorders optional tags: the CRAM check compares sorted tags.
- A CRAM index returns only the last container of unplaced unmapped records for the region `*`: that region is read with one pass over the file.
- bwa-meth 0.2.10 writes unmapped records with 0x10 copied from the mate and SEQ as read: the dark rule tests unmapped read 2 in both orientations.
- Trim Galore 2.3.0 auto-detects poly-G and the adapter on the first 2,000 reads: the outcome is recorded per sample. Its options are case-sensitive, and its text report names cutadapt 4.0, which does not run.
- bwa-meth's extra bwa options must be glued (`-U17`).
- Parabricks refuses a read group without PU, its default `--memory-limit` is 70% of the node's RAM, and its `-U` warning names no value.
- Picard's `--version` exits 1: the versions line ignores the exit code and reads the version.
- Nextflow creates the trace file of a launch before the script runs: the overwrite guard looks at sample folders, not the run folder.
- MethylDackel 0.6.2 `--nOT` and `--nOB` count each read's integers from its leftmost and rightmost genome end, soft clip included, not from its 5' end.
- htslib 1.21 and earlier fetched CRAM references from the EBI server when `REF_PATH` was unset: the tasks set `REF_PATH` and `REF_CACHE` to paths that do not exist.
- Python 3.14 starts `multiprocessing` pools with `forkserver`, whose semaphores live in `/dev/shm` by name: the contig-parallel scripts use a fork-context `ProcessPoolExecutor` that stops at the first dead worker.

<a id="verified-options"></a>
## Verified options

Each option below was read in the help of the tool in the pinned image and exercised by the end-to-end test or, for Parabricks, by its dry run and a GPU run.

| Tool | Options used |
|---|---|
| Trim Galore 2.3.0 | `--paired`, `--quality`, `--length`, `--clip_R2`, `--three_prime_clip_R1`, `--illumina`, `--poly_g`, `--no_poly_g`, `--cores`, `--compression`, `--basename`, `-o`, `--fastqc`, `--version` |
| Parabricks 4.8.0-1 `fq2bam_meth` | `--ref`, `--in-fq` with read group, `--out-bam`, `--bwa-options`, `--no-markdups`, `--out-duplicate-metrics`, `--optical-duplicate-pixel-distance`, `--memory-limit`, `--bwa-primary-cpus`, `--num-gpus`, `--low-memory`, `--monitor-usage`, `--tmp-dir`, `--dry-run`, `--x3`, and `pbrun version` |
| bwa-meth 0.2.10, bwa 0.7.19 | `--reference`, `-t`, `--read-group`, glued `-U17 -K10000000`, `index`, `--version`, `BWA_METH_SKIP_TIME_CHECKS` |
| samtools 1.22.1 | `view -C -T --write-index -@`, `index`, `flagstat`, `stats`, `idxstats`, `--version`, `htsfile` |
| samtools 1.24 (bwa-meth image) | `view -b -N ^FILE -U --save-counts --remove-flags --keep-tag -F -c --no-PG -T -@ -e`, `index`, `idxstats`, `sort -N`, `faidx` |
| MethylDackel 0.6.2 | `extract -@ -q -p --maxInsertSize --CHG --CHH -o --nOT --nOB`, `mbias -@ -q -p --maxInsertSize --noCpG --CHG --CHH --txt`, `--version` |
| Picard 3.4.0 | `MarkDuplicates --INPUT --OUTPUT --METRICS_FILE --REMOVE_DUPLICATES --OPTICAL_DUPLICATE_PIXEL_DISTANCE --VALIDATION_STRINGENCY --PROGRAM_RECORD_ID null --TMP_DIR` with `-Xmx` |
| bgzip (HTSlib 1.24) | `-@ -l -c -t` |

`samtools dict` and `bwameth.py index` in the reference step, `--remove-flags` in mode `both`, and the Parabricks duplicate flags in modes `parabricks` and `both` have not yet run on real data in this repository, and an end-to-end run with the pinned images in CI is the next test to add for them.
