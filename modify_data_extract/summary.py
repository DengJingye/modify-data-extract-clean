"""Summarize batch extraction reports and optionally draw QC plots."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Summarize batch_run_report.json or a log containing that JSON.")
    parser.add_argument("--input", type=Path, required=True, help="batch_run_report.json or log with an embedded JSON object.")
    parser.add_argument("--out-dir", type=Path, default=Path("extract_task_stats"))
    return parser.parse_args(argv)


def load_batch_json(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    start = text.find("{")
    if start < 0:
        raise ValueError(f"No JSON object found in {path}")
    return json.loads(text[start:])


def summarize(data: dict) -> tuple[list[dict], dict]:
    per_stem = data.get("per_stem") or []
    if not per_stem:
        raise ValueError("No per_stem entries found.")

    rows = []
    for item in per_stem:
        checked = int(item.get("reads_checked", 0) or 0)
        matched = int(item.get("matched_reads", 0) or 0)
        written = int(item.get("written_ok", 0) or 0)
        frac = (written / checked) if checked else 0.0
        seq_bam = item.get("seq_bam", "")
        rows.append(
            {
                "stem": item.get("stem", ""),
                "bam_basename": Path(seq_bam).name if seq_bam else "",
                "reads_in_seq_bam": checked,
                "matched_anchor_insert": matched,
                "written_ok_jsonl": written,
                "match_fraction": round(frac, 6),
                "seq_bam": seq_bam,
            }
        )

    fracs = np.array([row["match_fraction"] for row in rows], dtype=np.float64)
    checked_arr = np.array([row["reads_in_seq_bam"] for row in rows], dtype=np.int64)
    total_reads = int(sum(row["reads_in_seq_bam"] for row in rows))
    total_written = int(sum(row["written_ok_jsonl"] for row in rows))
    overall_frac = (total_written / total_reads) if total_reads else 0.0
    summary = {
        "stems_ok_from_log": int(data.get("stems_ok", len(rows))),
        "stems_requested": int(data.get("stems_requested", len(rows))),
        "stems_skipped": int(data.get("stems_skipped", 0)),
        "n_sequence_bam": len(rows),
        "total_reads_all_bams": total_reads,
        "total_extracted_written_ok": total_written,
        "overall_extract_fraction": round(float(overall_frac), 8),
        "per_bam_match_fraction_mean": float(np.mean(fracs)),
        "per_bam_match_fraction_median": float(np.median(fracs)),
        "per_bam_match_fraction_min": float(np.min(fracs)),
        "per_bam_match_fraction_max": float(np.max(fracs)),
        "read_count_min": int(np.min(checked_arr)),
        "read_count_max": int(np.max(checked_arr)),
        "note": "written_ok_jsonl counts reads passing anchor/insert filters and having aligned movetable+CCF5 slices.",
    }
    return rows, summary


def write_outputs(rows: list[dict], summary: dict, out_dir: Path) -> dict[str, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "per_bam_stats.tsv"
    summary_path = out_dir / "summary.json"
    plot_path = out_dir / "extract_task_summary_plots.png"

    columns = [
        "stem",
        "bam_basename",
        "reads_in_seq_bam",
        "matched_anchor_insert",
        "written_ok_jsonl",
        "match_fraction",
        "seq_bam",
    ]
    with tsv_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    plot_status = _write_plots(rows, plot_path)
    return {"table": str(tsv_path), "summary": str(summary_path), "plot": plot_status}


def _write_plots(rows: list[dict], plot_path: Path) -> str:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return "matplotlib not installed; skipped PNG"

    fracs = np.array([row["match_fraction"] for row in rows], dtype=np.float64)
    checked_arr = np.array([row["reads_in_seq_bam"] for row in rows], dtype=np.int64)
    n_bam = len(rows)
    total_reads = int(sum(row["reads_in_seq_bam"] for row in rows))
    total_written = int(sum(row["written_ok_jsonl"] for row in rows))
    overall_frac = (total_written / total_reads) if total_reads else 0.0

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    ax = axes[0, 0]
    ax.hist(fracs, bins=40, color="#3B82A0", edgecolor="white", alpha=0.92)
    ax.axvline(float(np.median(fracs)), color="#B23A48", linestyle="--", label=f"median={np.median(fracs):.4f}")
    ax.set_xlabel("Extract fraction")
    ax.set_ylabel("Number of BAM tiles")
    ax.set_title("Per-tile extract-rate distribution")
    ax.legend()

    ax = axes[0, 1]
    order = np.argsort(fracs)
    ax.plot(np.arange(n_bam), fracs[order], color="#146C60", linewidth=1.0)
    ax.set_xlabel("BAM tiles sorted by extract fraction")
    ax.set_ylabel("Extract fraction")
    ax.set_title("Sorted extraction rate")

    ax = axes[1, 0]
    ax.scatter(checked_arr, fracs, s=10, alpha=0.4, color="#2D4263")
    ax.set_xlabel("Reads scanned")
    ax.set_ylabel("Extract fraction")
    ax.set_title("Tile size vs extraction rate")

    ax = axes[1, 1]
    sorted_frac = np.sort(fracs)
    y = (np.arange(1, n_bam + 1)) / n_bam
    ax.plot(sorted_frac, y, color="#7A4EAB", linewidth=1.4)
    ax.set_xlabel("Extract fraction")
    ax.set_ylabel("CDF")
    ax.set_title("Cumulative distribution")

    fig.suptitle(
        f"n_BAM={n_bam} | total_reads={total_reads:,} | extracted={total_written:,} | overall={overall_frac:.4%}",
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(plot_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return str(plot_path)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        rows, summary = summarize(load_batch_json(args.input))
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return 1
    outputs = write_outputs(rows, summary, args.out_dir)
    print(json.dumps({"summary": summary, "outputs": outputs}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
