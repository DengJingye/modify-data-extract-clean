"""Core extraction workflow."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pysam

from .anchors import canonical_insert, find_regions, split_insert
from .signal_io import (
    base_boundaries_from_moves,
    ccf5_read_id,
    decode_ccf5_signal,
    infer_samples_per_move,
    iter_sequence_records,
    load_movetable_records,
    mv_values,
    open_ccf5,
)


@dataclass(frozen=True)
class ExtractConfig:
    out_root: Path
    signal_dir: Path
    pyccf5_path: Path
    seq_bam: Path | None = None
    movetable_bam: Path | None = None
    ccf5: Path | None = None
    max_reads: int = 200
    max_matches: int = 5
    a_max_mismatch: int = 3
    b_max_mismatch: int = 5
    min_insert_len: int = 29
    max_insert_len: int = 0
    left_randomer_len: int = 14
    right_randomer_len: int = 14
    modified_region: str = ""
    signal_samples_per_move: int = 0


SUMMARY_FIELDS = [
    "read_id",
    "ccf5_read_id",
    "orientation",
    "score",
    "region_start",
    "region_end",
    "region_len",
    "left_anchor_mismatches",
    "right_anchor_mismatches",
    "insert_len",
    "left_randomer",
    "modified_region",
    "right_randomer",
    "mv_tag_first_value",
    "mv_len",
    "move_start",
    "move_end",
    "movetable_segment_len",
    "samples_per_move",
    "signal_len",
    "signal_start",
    "signal_end",
    "signal_segment_len",
    "status",
]


def resolve_inputs(stem: str, config: ExtractConfig, *, allow_ccf5_override: bool = True) -> tuple[Path, Path, Path]:
    seq_bam = config.seq_bam or config.out_root / "5mC" / "bam" / f"{stem}.bam"
    movetable_bam = config.movetable_bam or config.out_root / "MOVETABLE" / f"{stem}.bam"
    if allow_ccf5_override and config.ccf5 is not None:
        ccf5_path = config.ccf5
    else:
        ccf5_path = config.signal_dir / f"{stem}.ccf5"
    return seq_bam, movetable_bam, ccf5_path


def _check_required_paths(paths: list[Path]) -> None:
    for path in paths:
        if not path.exists():
            raise FileNotFoundError(path)


def _select_reads(stem: str, config: ExtractConfig) -> tuple[list[tuple[pysam.AlignedSegment, object]], int]:
    seq_bam, _, _ = resolve_inputs(stem, config)
    selected: list[tuple[pysam.AlignedSegment, object]] = []
    reads_checked = 0

    for rec in iter_sequence_records(seq_bam, config.max_reads):
        reads_checked += 1
        hit = None
        for candidate in find_regions(
            rec.query_sequence,
            config.a_max_mismatch,
            config.b_max_mismatch,
            config.min_insert_len,
            config.max_insert_len,
        ):
            _, canonical_seq = canonical_insert(rec.query_sequence, candidate)
            _, candidate_modified, _ = split_insert(
                canonical_seq,
                config.left_randomer_len,
                config.right_randomer_len,
            )
            if config.modified_region and candidate_modified.upper() != config.modified_region.upper():
                continue
            hit = candidate
            break

        if hit is None:
            continue
        selected.append((rec, hit))
        if config.max_matches > 0 and len(selected) >= config.max_matches:
            break

    return selected, reads_checked


def _signal_decode_mode(ccf5) -> str:
    try:
        ids, n_ids = ccf5.get_read_ids()
        if n_ids and len(ids) > 0:
            probe = ccf5.get_read(ids[0], aux="all")
            if "lvdsmid" in probe and probe.get("lvdsmid") is not None:
                return "(signal-lvdsmid)*unit"
    except Exception:
        pass
    return "K*scale*(uint16(signal)+offset)+B"


def run_stem(
    stem: str,
    config: ExtractConfig,
    out_dir: Path,
    *,
    quiet: bool = False,
    allow_ccf5_override: bool = True,
) -> dict:
    """Extract one stem and write JSONL, FASTA, TSV and run report files."""
    seq_bam, movetable_bam, ccf5_path = resolve_inputs(stem, config, allow_ccf5_override=allow_ccf5_override)
    _check_required_paths([seq_bam, movetable_bam, ccf5_path, config.pyccf5_path])
    out_dir.mkdir(parents=True, exist_ok=True)

    selected, reads_checked = _select_reads(stem, config)

    ccf5 = open_ccf5(ccf5_path, config.pyccf5_path)
    try:
        report = _write_outputs(stem, config, out_dir, seq_bam, movetable_bam, ccf5_path, ccf5, selected, reads_checked)
    finally:
        ccf5.close()

    if not quiet:
        print(json.dumps(report, indent=2))
    return report


def _write_outputs(
    stem: str,
    config: ExtractConfig,
    out_dir: Path,
    seq_bam: Path,
    movetable_bam: Path,
    ccf5_path: Path,
    ccf5,
    selected: list[tuple[pysam.AlignedSegment, object]],
    reads_checked: int,
) -> dict:
    summary_path = out_dir / "matched_reads.tsv"
    fasta_path = out_dir / "insert_sequences.fasta"
    jsonl_path = out_dir / "records.jsonl"
    manifest_path = out_dir / "slice_manifest.tsv"
    move_records = load_movetable_records(movetable_bam, {rec.query_name for rec, _ in selected})
    decode_mode = _signal_decode_mode(ccf5)
    written = 0

    with (
        summary_path.open("w", newline="") as summary_fh,
        manifest_path.open("w", newline="") as manifest_fh,
        fasta_path.open("w") as fasta_fh,
        jsonl_path.open("w") as jsonl_fh,
    ):
        summary_writer = csv.DictWriter(summary_fh, fieldnames=SUMMARY_FIELDS, delimiter="\t")
        manifest_writer = csv.DictWriter(manifest_fh, fieldnames=SUMMARY_FIELDS, delimiter="\t")
        summary_writer.writeheader()
        manifest_writer.writeheader()

        for rec, hit in selected:
            read_id = rec.query_name
            seq = rec.query_sequence.upper()
            ins_start = hit.insert_start
            ins_end = hit.insert_end
            region_seq = seq[ins_start:ins_end]
            row = _base_summary_row(read_id, seq, hit, config)

            move_rec = move_records.get(read_id)
            if move_rec is None:
                row["status"] = "missing_movetable"
                summary_writer.writerow(row)
                continue

            try:
                mv_tag_first, moves = mv_values(move_rec)
                signal_rec = ccf5.get_read(ccf5_read_id(read_id), aux="all")
                signal = decode_ccf5_signal(signal_rec)
                boundaries = base_boundaries_from_moves(moves, len(seq))
                move_start = boundaries[ins_start]
                move_end = boundaries[ins_end]
                samples_per_move = infer_samples_per_move(
                    len(signal),
                    len(moves),
                    config.signal_samples_per_move,
                )
                signal_start = min(len(signal), max(0, move_start * samples_per_move))
                signal_end = min(len(signal), max(signal_start, move_end * samples_per_move))
                movetable_segment = np.asarray(moves[move_start:move_end], dtype=np.int8)
                signal_segment = signal[signal_start:signal_end]

                row.update(
                    {
                        "mv_tag_first_value": mv_tag_first,
                        "mv_len": len(moves),
                        "move_start": move_start,
                        "move_end": move_end,
                        "movetable_segment_len": len(movetable_segment),
                        "samples_per_move": samples_per_move,
                        "signal_len": len(signal),
                        "signal_start": signal_start,
                        "signal_end": signal_end,
                        "signal_segment_len": len(signal_segment),
                        "status": "ok",
                    }
                )
                fasta_fh.write(f">{read_id}|{hit.orientation}|insert={ins_start}-{ins_end}\n")
                fasta_fh.write(f"{region_seq}\n")
                jsonl_fh.write(
                    json.dumps(
                        {
                            "read_id": read_id,
                            "sequence": region_seq,
                            "signal": signal_segment.astype(float).tolist(),
                            "movetable": movetable_segment.astype(int).tolist(),
                        },
                        ensure_ascii=True,
                    )
                    + "\n"
                )
                written += 1
            except Exception as exc:
                row["status"] = f"error:{type(exc).__name__}:{exc}"

            summary_writer.writerow(row)
            manifest_writer.writerow(row)

    report = {
        "stem": stem,
        "seq_bam": str(seq_bam),
        "movetable_bam": str(movetable_bam),
        "ccf5": str(ccf5_path),
        "signal_decode": decode_mode,
        "config": _json_ready_config(config),
        "reads_checked": reads_checked,
        "matched_reads": len(selected),
        "written_ok": written,
        "summary": str(summary_path),
        "manifest": str(manifest_path),
        "fasta": str(fasta_path),
        "jsonl": str(jsonl_path),
        "jsonl_fields": ["read_id", "sequence", "signal", "movetable"],
        "sequence_span": "insert_only_14nt_randomer_plus_modified_plus_14nt_randomer",
        "signal_in_jsonl": "decoded_physical_not_raw_storage",
    }
    (out_dir / "run_report.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def _base_summary_row(read_id: str, seq: str, hit, config: ExtractConfig) -> dict[str, object]:
    row = {field: "" for field in SUMMARY_FIELDS}
    _, canonical_seq = canonical_insert(seq, hit)
    left_randomer, modified_region, right_randomer = split_insert(
        canonical_seq,
        config.left_randomer_len,
        config.right_randomer_len,
    )
    row.update(
        {
            "read_id": read_id,
            "ccf5_read_id": ccf5_read_id(read_id),
            "orientation": hit.orientation,
            "score": hit.score,
            "region_start": hit.insert_start,
            "region_end": hit.insert_end,
            "region_len": hit.insert_len,
            "left_anchor_mismatches": hit.left.mismatches,
            "right_anchor_mismatches": hit.right.mismatches,
            "insert_len": hit.insert_len,
            "left_randomer": left_randomer,
            "modified_region": modified_region,
            "right_randomer": right_randomer,
        }
    )
    return row


def _json_ready_config(config: ExtractConfig) -> dict:
    data = asdict(config)
    return {key: str(value) if isinstance(value, Path) else value for key, value in data.items()}
