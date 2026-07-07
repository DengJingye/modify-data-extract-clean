"""Validate target C methylation scores from BAM MM/ML tags."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from statistics import mean, median
from typing import Optional

import pysam


@dataclass
class TargetCall:
    read_id: str
    region_span: str
    region_start: int
    insert_start: int
    target_pos: int
    target_offset_in_insert: int
    target_base: str
    ml_score: Optional[int]
    status: str
    mm_called: bool
    mm_calls_for_c: int
    target_c_ordinal: Optional[int]
    target_ml_index: Optional[int]
    mm_tag: str
    ml_tag_len: int


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Validate the extracted central C site by linking matched_reads.tsv to BAM MM/ML tags."
    )
    parser.add_argument("--bam", type=Path, required=True, help="Original BAM containing MM/ML tags.")
    parser.add_argument("--matched-tsv", type=Path, required=True, help="matched_reads.tsv from extraction.")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output directory for validation files.")
    parser.add_argument("--anchor-a-len", type=int, default=20)
    parser.add_argument("--anchor-b-len", type=int, default=35)
    parser.add_argument("--target-offset-in-insert", type=int, default=14)
    parser.add_argument(
        "--region-span",
        choices=["auto", "insert", "full"],
        default="auto",
        help="Interpret region_start/region_end as insert-only, full A-to-B, or infer from row lengths.",
    )
    parser.add_argument("--ml-threshold", type=int, default=200)
    parser.add_argument("--max-reads", type=int, default=0, help="Limit matched rows; <=0 means all.")
    return parser.parse_args(argv)


def load_matched_rows(path: Path, max_reads: int = 0) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open("r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            if row.get("status") not in ("", None, "ok"):
                continue
            rows.append(row)
            if max_reads > 0 and len(rows) >= max_reads:
                break
    return rows


def get_mm_ml_tags(rec: pysam.AlignedSegment) -> tuple[str, list[int]]:
    mm = rec.get_tag("MM") if rec.has_tag("MM") else ""
    ml_raw = rec.get_tag("ML") if rec.has_tag("ML") else []
    if isinstance(ml_raw, (bytes, bytearray)):
        ml = list(ml_raw)
    else:
        try:
            ml = [int(x) for x in ml_raw]
        except TypeError:
            ml = [int(ml_raw)] if ml_raw is not None else []
    return mm, ml


def parse_mm_c_calls(seq: str, mm_tag: str, ml_tag: list[int]) -> list[tuple[int, int, int, int]]:
    """Return (query_pos_of_C, ml_score, target_c_ordinal, target_ml_index).

    SAM MM deltas for C+m advance over C bases only, not over all query bases.
    ML values follow the order of the modification calls listed in MM.
    """
    seq = seq.upper()
    c_positions = [idx for idx, base in enumerate(seq) if base == "C"]
    if not mm_tag or not c_positions:
        return []

    groups = [group for group in mm_tag.split(";") if group]
    ml_idx = 0
    calls: list[tuple[int, int, int, int]] = []
    for group in groups:
        parts = group.split(",")
        head = parts[0]
        deltas = []
        for value in parts[1:]:
            if value == "":
                continue
            try:
                deltas.append(int(value))
            except ValueError:
                continue

        if not head.startswith("C+m"):
            ml_idx += len(deltas)
            continue

        c_idx = -1
        for delta in deltas:
            c_idx += delta + 1
            if 0 <= c_idx < len(c_positions) and ml_idx < len(ml_tag):
                calls.append((c_positions[c_idx], int(ml_tag[ml_idx]), c_idx, ml_idx))
            ml_idx += 1
        if ml_idx >= len(ml_tag):
            break
    return calls


def score_for_target_c(
    rec: pysam.AlignedSegment,
    target_pos: int,
) -> tuple[Optional[int], str, int, str, int, Optional[int], Optional[int]]:
    seq = rec.query_sequence or ""
    mm_tag, ml_tag = get_mm_ml_tags(rec)
    c_calls = parse_mm_c_calls(seq, mm_tag, ml_tag)
    call_map = {pos: (score, c_ordinal, ml_index) for pos, score, c_ordinal, ml_index in c_calls}
    score_tuple = call_map.get(target_pos)
    score = score_tuple[0] if score_tuple is not None else None
    c_ordinal = score_tuple[1] if score_tuple is not None else None
    ml_index = score_tuple[2] if score_tuple is not None else None
    base = seq[target_pos].upper() if 0 <= target_pos < len(seq) else "N"

    status = "ok"
    if not mm_tag:
        status = "missing_MM"
    elif not ml_tag:
        status = "missing_ML"
    elif base != "C":
        status = f"target_base_not_C:{base}"
    elif score is None:
        status = "target_C_not_mm_called"
    return score, status, len(c_calls), mm_tag, len(ml_tag), c_ordinal, ml_index


def parse_int(value: str | None, default: int = 0) -> int:
    if value in (None, ""):
        return default
    return int(value)


def infer_region_span(row: dict[str, str], args: argparse.Namespace) -> str:
    if args.region_span != "auto":
        return args.region_span
    region_len = parse_int(row.get("region_len"))
    insert_len = parse_int(row.get("insert_len"))
    if insert_len > 0 and region_len == insert_len:
        return "insert"
    if insert_len > 0 and region_len == args.anchor_a_len + insert_len + args.anchor_b_len:
        return "full"
    return "insert"


def target_position_from_row(row: dict[str, str], args: argparse.Namespace) -> tuple[str, int, int, int]:
    region_span = infer_region_span(row, args)
    region_start = parse_int(row.get("region_start"))
    insert_start = region_start
    if region_span == "full":
        orientation = (row.get("orientation") or "fwd").lower()
        left_anchor_len = args.anchor_b_len if orientation == "rev" else args.anchor_a_len
        insert_start = region_start + left_anchor_len
    target_pos = insert_start + args.target_offset_in_insert
    return region_span, region_start, insert_start, target_pos


def collect_target_calls(args: argparse.Namespace) -> tuple[list[TargetCall], int]:
    rows = load_matched_rows(args.matched_tsv, max_reads=args.max_reads)
    row_map = {row["read_id"]: row for row in rows if row.get("read_id")}
    wanted_ids = set(row_map)
    per_read: list[TargetCall] = []
    found = 0

    with pysam.AlignmentFile(str(args.bam), "rb") as bam:
        for rec in bam.fetch(until_eof=True):
            if rec.query_name not in wanted_ids:
                continue
            found += 1
            row = row_map[rec.query_name]
            region_span, region_start, insert_start, target_pos = target_position_from_row(row, args)
            score, status, mm_calls_for_c, mm_tag, ml_tag_len, c_ordinal, ml_index = score_for_target_c(
                rec,
                target_pos,
            )
            seq = rec.query_sequence or ""
            per_read.append(
                TargetCall(
                    read_id=rec.query_name,
                    region_span=region_span,
                    region_start=region_start,
                    insert_start=insert_start,
                    target_pos=target_pos,
                    target_offset_in_insert=args.target_offset_in_insert,
                    target_base=seq[target_pos].upper() if 0 <= target_pos < len(seq) else "N",
                    ml_score=score,
                    status=status,
                    mm_called=score is not None,
                    mm_calls_for_c=mm_calls_for_c,
                    target_c_ordinal=c_ordinal,
                    target_ml_index=ml_index,
                    mm_tag=mm_tag,
                    ml_tag_len=ml_tag_len,
                )
            )
            if found == len(wanted_ids):
                break
    return per_read, found


def histogram(values: list[int], bins: list[int]) -> list[tuple[str, int]]:
    counts = Counter()
    for value in values:
        for lo, hi in zip(bins[:-1], bins[1:]):
            if lo <= value < hi:
                counts[f"[{lo},{hi})"] += 1
                break
        else:
            counts[f"[{bins[-1]},inf)"] += 1
    labels = [f"[{lo},{hi})" for lo, hi in zip(bins[:-1], bins[1:])] + [f"[{bins[-1]},inf)"]
    return [(label, counts.get(label, 0)) for label in labels]


def write_validation_outputs(args: argparse.Namespace, per_read: list[TargetCall], found: int) -> dict:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    detail_path = args.out_dir / "per_read_scores.tsv"
    summary_path = args.out_dir / "summary.json"
    hist_path = args.out_dir / "score_histogram.tsv"

    columns = [
        "read_id",
        "region_span",
        "region_start",
        "insert_start",
        "target_pos",
        "target_offset_in_insert",
        "target_base",
        "ml_score",
        "status",
        "mm_called",
        "mm_calls_for_c",
        "target_c_ordinal",
        "target_ml_index",
        "mm_tag",
        "ml_tag_len",
    ]
    with detail_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for call in per_read:
            writer.writerow(
                {
                    "read_id": call.read_id,
                    "region_span": call.region_span,
                    "region_start": call.region_start,
                    "insert_start": call.insert_start,
                    "target_pos": call.target_pos,
                    "target_offset_in_insert": call.target_offset_in_insert,
                    "target_base": call.target_base,
                    "ml_score": "" if call.ml_score is None else call.ml_score,
                    "status": call.status,
                    "mm_called": int(call.mm_called),
                    "mm_calls_for_c": call.mm_calls_for_c,
                    "target_c_ordinal": "" if call.target_c_ordinal is None else call.target_c_ordinal,
                    "target_ml_index": "" if call.target_ml_index is None else call.target_ml_index,
                    "mm_tag": call.mm_tag,
                    "ml_tag_len": call.ml_tag_len,
                }
            )

    ml_values = [call.ml_score for call in per_read if isinstance(call.ml_score, int)]
    high_values = [score for score in ml_values if score > args.ml_threshold]
    called = len(ml_values)
    total = len(per_read)
    summary = {
        "bam": str(args.bam),
        "matched_tsv": str(args.matched_tsv),
        "total_matched_rows_used": total,
        "bam_records_found_for_rows": found,
        "target_offset_in_insert": args.target_offset_in_insert,
        "region_span_arg": args.region_span,
        "target_base_expected": "C",
        "ml_threshold": args.ml_threshold,
        "called_with_ml": called,
        "not_called_or_missing": total - called,
        "high_ml_count": len(high_values),
        "high_ml_fraction_among_called": (len(high_values) / called) if called else None,
        "high_ml_fraction_among_total": (len(high_values) / total) if total else None,
        "ml_min": min(ml_values) if ml_values else None,
        "ml_max": max(ml_values) if ml_values else None,
        "ml_mean": mean(ml_values) if ml_values else None,
        "ml_median": median(ml_values) if ml_values else None,
        "status_counter": dict(Counter(call.status for call in per_read)),
        "region_span_counter": dict(Counter(call.region_span for call in per_read)),
        "mm_ml_note": "MM C+m deltas advance by C-base ordinal; ML scores follow the listed C+m calls.",
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")

    with hist_path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["bin", "count"])
        writer.writerows(histogram(ml_values, [0, 25, 50, 75, 100, 128, 150, 175, 200, 225, 256]))

    return {"summary": summary, "detail": str(detail_path), "summary_path": str(summary_path), "histogram": str(hist_path)}


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    per_read, found = collect_target_calls(args)
    outputs = write_validation_outputs(args, per_read, found)
    print(json.dumps(outputs["summary"], indent=2))
    print(f"Wrote {outputs['detail']}")
    print(f"Wrote {outputs['summary_path']}")
    print(f"Wrote {outputs['histogram']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
