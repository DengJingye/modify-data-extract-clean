# Examples

This directory contains generic command templates only. Replace `/path/to/...`
with your own data locations before running.

## Single tile smoke test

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

## Production batch run

```bash
OUT_ROOT=/path/to/5mC_CG_OUT \
SIG_DIR=/path/to/5mC_CG \
PYCCF5=/path/to/pyccf5 \
OUT_DIR=/path/to/output/batch_all_tiles \
LOG=/path/to/output/extract_task.log \
bash scripts/run_batch_insert_only_nohup.sh
```

## Batch QC summary

```bash
summarize-extract-task \
  --input /path/to/output/batch_all_tiles/batch_run_report.json \
  --out-dir /path/to/output/extract_task_stats
```

## Target C MM/ML validation

```bash
validate-insert-c-ml \
  --bam /path/to/5mC_CG_OUT/5mC/bam/SAMPLE_TILE.bam \
  --matched-tsv /path/to/output/batch_all_tiles/SAMPLE_TILE/matched_reads.tsv \
  --out-dir /path/to/output/batch_all_tiles/SAMPLE_TILE/ml_stats \
  --target-offset-in-insert 14 \
  --ml-threshold 200
```
