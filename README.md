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

## What This Tool Does

`modify-data-extract` is designed for Nanopore single-molecule sequencing workflows where the sequence between two fixed anchors must be paired with the corresponding movement table and raw-signal slice. A typical extracted insert is:

```text
left randomer + modified motif + right randomer
```

For the original 5mC-CG use case, this is usually:

```text
14 nt randomer + CG + 14 nt randomer
```

The fixed anchors are used only to locate the insert. They are not written into the main JSONL output. This keeps downstream training or QC inputs focused on the target region rather than the constant flanking sequence.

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
  create_mock_data.py
  mock_data/          tiny synthetic BAM/pseudo-CCF5 dataset
  expected_output/    reproducible output from the bundled example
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

## Run the Bundled Example

The repository includes a tiny synthetic dataset under `examples/mock_data`. It contains artificial reads only and is intended for smoke tests, documentation screenshots and output-format inspection. The pseudo-CCF5 file is read by the bundled mock `pyccf5` module, so no real CCF5 installation is required for this example.

Install the package in editable mode:

```bash
python3 -m pip install -e ".[plot]"
```

Regenerate the synthetic inputs if needed:

```bash
python3 examples/create_mock_data.py
```

Run extraction on the demo tile:

```bash
extract-randomer-region \
  --stem DEMO_TILE \
  --out-root examples/mock_data/out_root \
  --signal-dir examples/mock_data/signal \
  --pyccf5-path examples/mock_data/pyccf5 \
  --out-dir demo_output/DEMO_TILE \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region CG
```

Expected summary:

```text
reads_checked: 3
matched_reads: 2
written_ok: 2
```

The same result is committed under `examples/expected_output/DEMO_TILE` for quick inspection.

Validate the target C against the synthetic `MM`/`ML` tags:

```bash
validate-insert-c-ml \
  --bam examples/mock_data/out_root/5mC/bam/DEMO_TILE.bam \
  --matched-tsv demo_output/DEMO_TILE/matched_reads.tsv \
  --out-dir demo_output/DEMO_TILE/ml_validation \
  --target-offset-in-insert 14 \
  --ml-threshold 200
```

Expected validation summary:

```text
total_matched_rows_used: 2
bam_records_found_for_rows: 2
called_with_ml: 2
high_ml_count: 1
status_counter: {"ok": 2}
```

Run the batch entry point and QC summary on the same demo dataset:

```bash
extract-randomer-region \
  --all-stems \
  --out-root examples/mock_data/out_root \
  --signal-dir examples/mock_data/signal \
  --pyccf5-path examples/mock_data/pyccf5 \
  --out-dir demo_output/batch \
  --max-reads 0 \
  --max-matches 0 \
  --modified-region CG \
  --no-progress

summarize-extract-task \
  --input demo_output/batch/batch_run_report.json \
  --out-dir demo_output/batch_qc
```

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

## Result Interpretation

For a successful extraction, `run_report.json` should show nonzero `matched_reads` and `written_ok`. If `matched_reads` is nonzero but `written_ok` is lower, inspect `matched_reads.tsv` for statuses such as `missing_movetable` or `error:*`, which usually indicate read-ID mismatch, missing CCF5 records or invalid movement tags.

The most useful columns in `matched_reads.tsv` are:

- `orientation`: whether the read was matched in forward or reverse-complement layout.
- `score`: total anchor mismatch count; lower values indicate a cleaner anchor match.
- `region_start` and `region_end`: insert coordinates on the read.
- `left_randomer`, `modified_region`, `right_randomer`: parsed insert components.
- `move_start` and `move_end`: movetable slice boundaries.
- `signal_start` and `signal_end`: decoded signal slice boundaries.
- `status`: `ok` means the sequence, movetable and signal slice were all written.

For the 5mC-CG use case, the validation command checks whether the target C at `target-offset-in-insert 14` appears in the BAM `MM`/`ML` tags. High `called_with_ml` and mostly `ok` statuses indicate that the extracted insert coordinate agrees with upstream modification annotation.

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

This repository intentionally excludes real raw sequencing data, production BAM/CCF5 files, local environments and internal paths. The only committed BAM/CCF5-like files are tiny synthetic examples under `examples/mock_data`.
