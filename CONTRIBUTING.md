# Contributing

Thank you for helping us improve this pipeline. This file explains how we propose, review and record changes, so that anyone using the pipeline (including people who are not bioinformaticians) can follow what changed and why.

## Before you start

1. Read the [README](README.md) and the notes in [`docs/`](docs/), especially [`docs/pipeline_notes.md`](docs/pipeline_notes.md) (what each module does, why, and the tool behaviours the code works around).
1. Open an issue describing the problem or the change you want (a bug, a new parameter, a new tool, a documentation gap). Small typo fixes can skip this step.

## Branches

Every change starts in its own branch, so that `main` stays runnable at all times, and the branch is named after the kind of change and a short description:

```txt
feat/reference-roles-table
fix/cram-unplaced-records
docs/readme-slurm-section
```

## Commits

Commit messages are short, direct and instructional: they say what is added, changed, removed or fixed, without long explanations (those go in the pull request, in `CHANGELOG.md` or in `docs/`). We follow The Turing Way for the shape of the message: a summary line of 50 characters or fewer in the imperative mood ("add", not "added"), and, when a body is needed, a blank line followed by lines wrapped at about 72 characters that explain what changed and why.

The Turing Way does not define commit prefixes, so the prefixes below are the convention of this repository, shared with `nanopore-microbiome`. `deprecated:`, `remove:` and `security:` mirror the categories of [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), the changelog format that The Turing Way recommends, and `docs:`, `test:` and `build:` are types recommended by @commitlint/config-conventional, which the [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/) specification cites as examples (the specification itself mandates only `feat:` and `fix:`).

| Prefix | Use it when you... | Example |
|---|---|---|
| `add:` | add a new file, module, parameter file or reference | `add: example parameters for GRCh38` |
| `feat:` | add a new capability to the pipeline | `feat: reference step with genome and spike-ins` |
| `up:` | update something that already exists (versions, defaults, wording) | `up: samtools to 1.25 in versions.txt` |
| `fix:` | fix a bug or a wrong result | `fix: unplaced records of the CRAM check` |
| `deprecated:` | mark something as obsolete that still works | `deprecated: md_threads in favor of labels` |
| `remove:` | delete a file, parameter or feature | `remove: unused stub profile` |
| `security:` | fix something that exposes data or credentials | `security: stop publishing the drop list` |
| `docs:` | change only documentation | `docs: explain the dark-read rule` |
| `test:` | add or change tests and test data | `test: toy genome for the reference step` |
| `build:` | change images, CI or how the pipeline is built | `build: CI with lint, unit tests and stub runs` |

Keep one logical change per commit (an atomic commit), so a single commit can be reverted without undoing unrelated work. Stage files by name (`git add src/modules/trim_galore.nf`) instead of `git add .`, and never commit generated files (`work/`, `results/`, `genomes/`, images), except small test fixtures under `tests/`.

## Code style

- Nextflow DSL2 under the strict syntax of Nextflow 26.10, one process per tool step, grouped in `src/modules/` and wired in `src/sub_workflows/`. `nextflow lint src/` must report no error and no warning.
- No comments inside code. The reason behind a choice is written in [`docs/pipeline_notes.md`](docs/pipeline_notes.md), under the section of the module, in the same commit that introduces the choice. Python scripts open with a docstring that says what they check and write, and point to that section.
- Every tool runs from a public image pinned by digest in `src/nextflow.config` and listed with its tag in `containers/versions.txt`. `tests/unit/test_containers.py` fails when the two disagree.
- Every process has a `stub:` block (a placeholder command that writes empty or minimal output files), so the wiring can be tested without data or images.
- A script that checks something stops with a line that starts with `STOP` on standard error and a non-zero exit, so the run ends at the first failed check.
- Files use LF line endings (enforced by `.gitattributes`), because Slurm rejects scripts with Windows (CRLF) line breaks.

## Testing

Before opening a pull request, run from the repository root:

```sh
python -m pytest -q tests/unit
nextflow lint src/
nextflow run src/main.nf -profile test -stub-run
nextflow run src/main.nf -profile test -stub-run --step reference
nextflow run src/main.nf -profile test,stub -stub-run
```

Remove `tests/results/` between stub runs, since a new launch refuses to publish into an existing sample or reference folder. The GitHub Actions workflow runs the same commands, plus the stub of every example parameter file and two launches that must be refused. When a change affects results (a new tool version, a different threshold), also run the end-to-end test on simulated reads described in [`tests/README.md`](tests/README.md) and, where you can, a small real subset, and report the before and after numbers in a comment on the pull request.

## Pull requests and review

1. Push your branch and open a pull request against `main`.
1. Write the title and the description so that they can serve as the message of the commit that brings the branch into `main`: the title follows the rules of a commit summary above, and the description says what was added, changed or removed, without test logs or review notes.
1. Report how you tested the change (unit tests, stub runs, end-to-end test, numbers) in a comment on the pull request.
1. Add the change to the `Unreleased` section of [`CHANGELOG.md`](CHANGELOG.md).
1. At least one reviewer other than the author approves it before merging. Scientific choices (thresholds, filters, tools) are reviewed by the maintainer.

## Data protection

Never commit sequencing data, samplesheets with participant information, or alignments. The `.gitignore` blocks the common formats, but it is the author's responsibility to check `git status` before each commit.
