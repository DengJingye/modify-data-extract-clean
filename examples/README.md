# Examples

This directory contains a runnable synthetic dataset plus command templates for real data.

## Directory Contents

```text
examples/
  create_mock_data.py       regenerate the synthetic demo BAM and pseudo-CCF5 files
  mock_data/                tiny artificial inputs for local smoke tests
  expected_output/          output generated from the bundled demo
  README.md                 this file
```

The files under `mock_data` are fully synthetic and intentionally small. They are useful for checking installation, command-line arguments and output formats. They should not be used for biological interpretation.

## Synthetic Single-Tile Run

From the repository root:

```bash
python3 -m pip install -e ".[plot]"
python3 examples/create_mock_data.py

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

Expected counts:

```text
reads_checked: 3
matched_reads: 2
written_ok: 2
```

The committed reference output is available at:

```text
examples/expected_output/DEMO_TILE/
```

## Synthetic MM/ML Validation

```bash
validate-insert-c-ml \
  --bam examples/mock_data/out_root/5mC/bam/DEMO_TILE.bam \
  --matched-tsv demo_output/DEMO_TILE/matched_reads.tsv \
  --out-dir demo_output/DEMO_TILE/ml_validation \
  --target-offset-in-insert 14 \
  --ml-threshold 200
```

Expected validation result:

```text
total_matched_rows_used: 2
bam_records_found_for_rows: 2
called_with_ml: 2
high_ml_count: 1
status_counter: {"ok": 2}
```

Reference validation files are available at:

```text
examples/expected_output/DEMO_TILE/ml_validation/
```

## Synthetic Batch QC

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

Reference QC files are available at:

```text
examples/expected_output/batch_qc/
```

## Real Single-Tile Template

Replace `/path/to/...` with local production data paths.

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

## Real Batch Template

```bash
OUT_ROOT=/path/to/5mC_CG_OUT \
SIG_DIR=/path/to/5mC_CG \
PYCCF5=/path/to/pyccf5 \
OUT_DIR=/path/to/output/batch_all_tiles \
LOG=/path/to/output/extract_task.log \
bash scripts/run_batch_insert_only_nohup.sh
```

## Real Batch QC Summary

```bash
summarize-extract-task \
  --input /path/to/output/batch_all_tiles/batch_run_report.json \
  --out-dir /path/to/output/extract_task_stats
```

## Real Target C MM/ML Validation

```bash
validate-insert-c-ml \
  --bam /path/to/5mC_CG_OUT/5mC/bam/SAMPLE_TILE.bam \
  --matched-tsv /path/to/output/batch_all_tiles/SAMPLE_TILE/matched_reads.tsv \
  --out-dir /path/to/output/batch_all_tiles/SAMPLE_TILE/ml_stats \
  --target-offset-in-insert 14 \
  --ml-threshold 200
```
