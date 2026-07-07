"""BAM, movetable and CCF5 signal utilities."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Iterable

import numpy as np
import pysam


def ccf5_read_id(read_id: str) -> str:
    parts = read_id.rsplit("_", 2)
    if len(parts) == 3:
        return parts[0]
    return read_id


def mv_values(record: pysam.AlignedSegment) -> tuple[int, list[int]]:
    mv = record.get_tag("MV")
    values = list(mv)
    if not values:
        raise ValueError(f"empty MV tag for {record.query_name}")
    return int(values[0]), [int(x) for x in values[1:]]


def base_boundaries_from_moves(moves: list[int], seq_len: int) -> list[int]:
    event_starts: list[int] = []
    for idx, move in enumerate(moves):
        if move <= 0:
            continue
        event_starts.extend([idx] * move)

    starts = event_starts if len(event_starts) == seq_len else [0] + event_starts
    if len(starts) < seq_len:
        starts.extend([len(moves)] * (seq_len - len(starts)))
    starts = starts[:seq_len]
    return starts + [len(moves)]


def infer_samples_per_move(signal_len: int, move_len: int, override: int) -> int:
    if override > 0:
        return override
    if move_len <= 0:
        return 1
    return max(1, int(round(signal_len / move_len)))


def iter_sequence_records(seq_bam: Path, max_reads: int) -> Iterable[pysam.AlignedSegment]:
    with pysam.AlignmentFile(str(seq_bam), "rb") as bam:
        for idx, rec in enumerate(bam.fetch(until_eof=True), start=1):
            if max_reads > 0 and idx > max_reads:
                break
            if rec.query_sequence:
                yield rec


def load_movetable_records(movetable_bam: Path, read_ids: set[str]) -> dict[str, pysam.AlignedSegment]:
    found: dict[str, pysam.AlignedSegment] = {}
    with pysam.AlignmentFile(str(movetable_bam), "rb") as bam:
        for rec in bam.fetch(until_eof=True):
            if rec.query_name in read_ids:
                found[rec.query_name] = rec
                if len(found) == len(read_ids):
                    break
    return found


def open_ccf5(ccf5_path: Path, pyccf5_path: Path):
    sys.path.insert(0, str(pyccf5_path))
    import pyccf5  # type: ignore

    return pyccf5.Open(str(ccf5_path), "r", DEBUG=0)


def decode_ccf5_signal(read: dict) -> np.ndarray:
    """Decode CCF5 raw signal to physical values, matching pyccf5 plot_ccf5.py rules."""
    raw = np.asarray(read["signal"])
    if "lvdsmid" in read and read.get("lvdsmid") is not None:
        unit = float(read["unit"])
        lv = read["lvdsmid"]
        if isinstance(lv, np.ndarray) and lv.shape != ():
            return (raw - lv) * unit
        return (raw.astype(np.float64) - float(lv)) * unit

    k = float(read["K"])
    scale = float(read["scale"])
    offset = float(read["offset"])
    b = float(read["B"])
    encoded = raw.astype(np.uint16).astype(np.float64)
    return k * scale * (encoded + offset) + b
