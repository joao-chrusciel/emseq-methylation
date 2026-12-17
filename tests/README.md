# Tests

The tests of this repository are split in three levels, from the cheapest (unit tests of the Python scripts, which run in seconds on any machine) to the most expensive (an end-to-end run on simulated reads with the pinned images), so that each change can be checked at the level it touches before it reaches real data.

## Layout

```txt
tests/
├── unit/                    # pytest suites of the scripts in src/bin
├── e2e/
│   ├── check_stub.py        # assertions of a stub run (GPU path, no GPU)
│   ├── make_toy_reference.py
│   ├── simulate_emseq_reads.py
│   ├── check_e2e.py         # assertions of the end-to-end run
│   └── md_read_ends.py      # MethylDackel read-end measurement
└── data/
    ├── samplesheet_test.csv # S1 with two lanes, S2 with one
    ├── raw/                 # empty placeholder FASTQ files (stub only)
    └── reference/
        ├── test.fa, test.fa.fai, BwamethIndex/   # empty placeholders (stub only)
        └── genome/test_genome.fa.gz              # three short contigs with Ensembl headers
```

The files under `data/raw/` and `data/reference/` (except `genome/`) are empty on purpose, since a stub run only checks that each process receives and publishes the right files and never reads their content. `test_genome.fa.gz` is a real, tiny FASTA (three contigs with Ensembl-style headers), used by the stub of the reference step and by the unit tests of `build_reference.py`.

## Unit tests

```sh
python -m pytest -q tests/unit
```

Each suite tests one script of `src/bin` with small inputs written by the test itself (a few SAM records, a short FASTA, a two-row table), covering the expected output and the cases in which the script must stop (a malformed input, a missing file, a failed gate). `test_containers.py` also checks that every image of `src/nextflow.config` is pinned by digest and that the tags and digests agree with `containers/versions.txt`. The CI runs them on Python 3.10 and 3.12 with `-W error::DeprecationWarning`.

## Stub runs

A stub run (`-stub-run`) replaces the command of each process by its `stub:` block, so the whole wiring (channels, joins by sample, publish folders, manifest) runs in a few seconds without data, images or GPU:

```sh
nextflow run src/main.nf -profile test -stub-run
nextflow run src/main.nf -profile test -stub-run --step reference
nextflow run src/main.nf -profile test,stub -stub-run --markdup both -w work/pb_both
python tests/e2e/check_stub.py --sample-dir tests/results/test_run/S1 --work-dir work/pb_both --prefix S1.emseq --sample S1 --markdup both --samples 2
```

The first run goes through the processing step with bwa-meth and Picard, the second through the reference step (genome plus the committed spike-ins), and the third through the Parabricks path, which `check_stub.py` then inspects in the work folder (the read group, the bwa options and the duplicate flags passed to `pbrun`, and which processes ran in each `--markdup` mode). Remove `tests/results/` between runs, since a new launch refuses to publish into an existing sample or reference folder. Inside the Parabricks image, `--pbrun` also checks that `pbrun fq2bam_meth --dry-run` accepted the argument set.

## End-to-end test on simulated reads

The end-to-end test runs the real tools on a toy reference (the two committed spike-ins plus `toy_decoy`, a synthetic contig carrying a mutated copy of a lambda segment) and on simulated directional EM-seq pairs with planted cases (all-G and G-run read 2, decoy chimeras rescued with XS > AS, short inserts, a lambda region with known CpG methylation). `check_e2e.py` then compares the package with the truth table of the simulation (what the filter removed, the methylation level of each region, the gates, the manifest). It needs `samtools` and `bwameth.py` on the path for the toy reference, and Docker or Apptainer for the run:

```sh
mkdir -p e2e
python tests/e2e/make_toy_reference.py --out-dir e2e/ref
python tests/e2e/simulate_emseq_reads.py --ref e2e/ref/toy.fa --out-dir e2e/reads --sample TOY
printf 'sample,fastq_1,fastq_2\nTOY,reads/TOY_1.fq.gz,reads/TOY_2.fq.gz\n' > e2e/samplesheet.csv
nextflow run src/main.nf -profile local,docker \
  --samplesheet e2e/samplesheet.csv --run_id e2e --results_root e2e/results \
  --reference_fasta e2e/ref/toy.fa --bwameth_index_dir e2e/ref/BwamethIndex
python tests/e2e/check_e2e.py --package e2e/results/e2e/TOY --prefix TOY.emseq \
  --truth e2e/reads/truth.tsv --ref e2e/ref/toy.fa --out e2e/check_e2e.tsv
```

These scripts come from the first deployed version and have not yet been run on the layout of the restructured pipeline (per-sample folders under `results_root/run_id`), so the commands above are the intended procedure rather than a tested one. Adding them as a CI job with the pinned images is the next step of the test suite.

## MethylDackel read ends

`md_read_ends.py` measures which end of each read the four integers of `--nOT` and `--nOB` remove, on a synthetic contig with a CpG every 3 bases (`make` writes the contig and the SAM file, `check` reads the bedGraphs of one run without exclusion and four runs with one integer set). It is a measurement of tool behaviour rather than a regression test, and its result is in [`docs/pipeline_notes.md`](../docs/pipeline_notes.md#read-ends).

## Continuous integration

`.github/workflows/ci.yml` runs at each push to `main` and at each pull request: the unit tests, `nextflow lint src/`, the three stub runs above (the Parabricks one in the three `--markdup` modes, each checked by `check_stub.py`), the stub of each example file in `parameters/`, and two launches that must be refused before any task starts (an unknown parameter, and `--markdup both` with `--aligner bwameth`).
