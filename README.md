# modify-data-extract

Extract anchor-delimited randomer/modification regions from long-read sequencing data, then export the matched sequence slice together with aligned movetable and decoded CCF5 signal.

The main output sequence is the insert between two fixed anchors:

```text
14 nt randomer + modified region + 14 nt randomer
```

Fixed anchors are used for locating the insert only. They are not written into `records.jsonl`.

## Features

- Finds fixed A/B anchors on each read with sliding-window Hamming matching.
- Supports forward and reverse-complement layouts.
- Filters the insert by length and optional modified-region sequence, such as `CG`.
- Links sequence BAM, movetable BAM and CCF5 signal records by read ID.
- Converts read-base coordinates to movetable and signal coordinates through the `MV` tag.
- Writes clean JSONL, FASTA, TSV and JSON reports for downstream analysis.
- Provides batch extraction, batch QC summary and MM/ML target-C validation commands.

## Repository Layout

```text
modify_data_extract/
  anchors.py      anchor matching and insert sequence helpers
  signal_io.py    BAM, MV tag and CCF5 signal utilities
  extractor.py    core extraction workflow
  cli.py          extraction command line interface
  summary.py      batch result summary and QC plotting
  validate.py     target C MM/ML validation
scripts/
  run_batch_insert_only_nohup.sh
  extract_randomer_region.py
  summarize_extract_task.py
  validate_insert_c_ml.py
docs/
  software_user_manual.md
  assets/
examples/
  README.md
```

## Installation

Python 3.9 or later is recommended.

```bash
cd /path/to/modify-data-extract
python3 -m pip install -e .
```

Required Python packages are declared in `pyproject.toml`: `numpy`, `pysam` and `tqdm`.

For QC plots, install the optional plotting dependency:

```bash
python3 -m pip install -e ".[plot]"
```

The CCF5 reader is provided externally. Point `--pyccf5-path` to the local directory that makes `pyccf5` importable.

## Input Convention

For a shared file stem such as `SAMPLE_TILE`, the default input layout is:

```text
{out_root}/5mC/bam/SAMPLE_TILE.bam
{out_root}/MOVETABLE/SAMPLE_TILE.bam
{signal_dir}/SAMPLE_TILE.ccf5
```

Single-tile runs can override these paths with `--seq-bam`, `--movetable-bam` and `--ccf5`.

## Quick Start

Single-tile smoke test:

```bash
extract-randomer-region \
  --stem SAMPLE_TILE \
  --out-root /path/to/5mC_CG_OUT \
  --signal-dir /path/to/5mC_CG \
  --pyccf5-path /path/to/pyccf5 \
  --out-dir demo_output/SAMPLE_TILE \
  --max-reads 5000 \
  --max-matches 10 \
  --modified-region CG
```

Production-style single tile:

```bash
extract-randomer-region \
  --stem SAMPLE_TILE \
  --out-root /path/to/5mC_CG_OUT \
  --signal-dir /path/to/5mC_CG \
  --pyccf5-path /path/to/pyccf5 \
  --out-dir output/SAMPLE_TILE \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region CG
```

Batch mode:

```bash
extract-randomer-region \
  --all-stems \
  --out-root /path/to/5mC_CG_OUT \
  --signal-dir /path/to/5mC_CG \
  --pyccf5-path /path/to/pyccf5 \
  --out-dir output/batch_all_tiles \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region CG
```

Or use the batch shell template:

```bash
OUT_ROOT=/path/to/5mC_CG_OUT \
SIG_DIR=/path/to/5mC_CG \
PYCCF5=/path/to/pyccf5 \
OUT_DIR=/path/to/output/batch_all_tiles \
LOG=/path/to/output/extract_task.log \
bash scripts/run_batch_insert_only_nohup.sh
```

## Main Outputs

Each single-stem output directory contains:

- `records.jsonl`: one JSON record per extracted read, with `read_id`, `sequence`, `signal` and `movetable`.
- `matched_reads.tsv`: anchor score, insert coordinates, randomer sequence, slice lengths and status.
- `slice_manifest.tsv`: extraction manifest with the same fields as `matched_reads.tsv`.
- `insert_sequences.fasta`: extracted insert sequences.
- `run_report.json`: run configuration and summary counts.

Batch mode additionally writes:

- `batch_run_report.json`: all processed stems and skipped stems.

## QC Summary

After a batch run:

```bash
summarize-extract-task \
  --input /path/to/output/batch_all_tiles/batch_run_report.json \
  --out-dir /path/to/output/extract_task_stats
```

Outputs:

- `per_bam_stats.tsv`: per-tile read count, extracted count and extraction fraction.
- `summary.json`: total counts and extraction-rate summary statistics.
- `extract_task_summary_plots.png`: extraction-rate distribution and CDF.

## Target C MM/ML Validation

The validation command checks whether the target C in the extracted insert can be found in the original BAM `MM`/`ML` modification tags.

```bash
validate-insert-c-ml \
  --bam /path/to/5mC_CG_OUT/5mC/bam/SAMPLE_TILE.bam \
  --matched-tsv /path/to/output/batch_all_tiles/SAMPLE_TILE/matched_reads.tsv \
  --out-dir /path/to/output/batch_all_tiles/SAMPLE_TILE/ml_stats \
  --target-offset-in-insert 14 \
  --ml-threshold 200
```

Important parsing rule: `MM:Z:C+m` deltas advance by C-base ordinal, not by raw query-sequence position. `ML:B:C` values correspond to the listed modification calls in order. The validator outputs `target_c_ordinal` and `target_ml_index` for manual auditing.

An internal validation run on one representative tile produced:

```text
matched reads: 786
BAM records found: 786
target C found in MM/ML: 786/786
ML > 200: 638/786
high-confidence fraction: 81.17%
ML mean: 220.46
ML median: 251.5
```

## Software Manual

A Chinese software user manual draft is provided at:

```text
docs/software_user_manual.md
```

The manual includes software overview, installation, command-line operation, input/output descriptions, batch processing and result validation.

## Notes for Public Release

This repository intentionally excludes raw sequencing data, BAM/CCF5 files, generated results, local environments and internal paths. Keep example commands generic when publishing.
