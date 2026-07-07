#!/usr/bin/env python3
"""Create a tiny synthetic dataset for the public quick-start example.

The generated BAM and pseudo-CCF5 files contain artificial reads only. They are
intended for command-line smoke tests and documentation screenshots, not for
biological interpretation.
"""

from __future__ import annotations

import json
from array import array
from pathlib import Path

import pysam


FIXED_A = "TAGACGTCCACTTTAATTCC"
FIXED_B = "ACAATTCTGTCCCGTCGCCGCTAAATATTCAAACG"
BASE_DIR = Path(__file__).resolve().parent
MOCK_DIR = BASE_DIR / "mock_data"
STEM = "DEMO_TILE"


def target_c_delta(seq: str, target_pos: int) -> int:
    return seq[:target_pos].upper().count("C")


def make_record(read_id: str, seq: str, target_pos: int | None, ml_score: int | None) -> pysam.AlignedSegment:
    rec = pysam.AlignedSegment()
    rec.query_name = read_id
    rec.flag = 4
    rec.query_sequence = seq
    rec.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    if target_pos is not None and ml_score is not None:
        rec.set_tag("MM", f"C+m,{target_c_delta(seq, target_pos)};")
        rec.set_tag("ML", array("B", [ml_score]))
    return rec


def make_movetable_record(read_id: str, seq: str) -> pysam.AlignedSegment:
    rec = pysam.AlignedSegment()
    rec.query_name = read_id
    rec.flag = 4
    rec.query_sequence = seq
    rec.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    rec.set_tag("MV", array("b", [5] + [1] * len(seq)))
    return rec


def write_bam(path: Path, records: list[pysam.AlignedSegment]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "mock", "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for rec in records:
            bam.write(rec)


def build_reads() -> tuple[list[pysam.AlignedSegment], list[pysam.AlignedSegment], dict]:
    left_1 = "ACGTACGTACGTAA"
    right_1 = "TTGCAAGTCGTAAC"
    insert_1 = left_1 + "CG" + right_1
    seq_1 = "GGGG" + FIXED_A + insert_1 + FIXED_B + "TTTT"
    target_1 = 4 + len(FIXED_A) + len(left_1)

    left_2 = "TGCATGCATGCATG"
    right_2 = "AACCGGTTAACCGG"
    insert_2 = left_2 + "CG" + right_2
    seq_2 = "CCCC" + FIXED_A + insert_2 + FIXED_B + "AAAA"
    target_2 = 4 + len(FIXED_A) + len(left_2)

    seq_3 = "ACGT" * 22

    reads = [
        make_record("read-demo-001", seq_1, target_1, 240),
        make_record("read-demo-002", seq_2, target_2, 185),
        make_record("read-demo-003", seq_3, None, None),
    ]
    moves = [make_movetable_record(rec.query_name, rec.query_sequence) for rec in reads]

    ccf5 = {"reads": {}}
    for idx, rec in enumerate(reads, start=1):
        signal_len = len(rec.query_sequence) * 5
        ccf5["reads"][rec.query_name] = {
            "signal": [(idx * 100 + i) % 4096 for i in range(signal_len)],
            "K": 1.0,
            "scale": 0.01,
            "offset": 0.0,
            "B": 0.0,
        }
    return reads, moves, ccf5


def main() -> int:
    reads, movetable_records, ccf5 = build_reads()
    write_bam(MOCK_DIR / "out_root" / "5mC" / "bam" / f"{STEM}.bam", reads)
    write_bam(MOCK_DIR / "out_root" / "MOVETABLE" / f"{STEM}.bam", movetable_records)
    signal_path = MOCK_DIR / "signal" / f"{STEM}.ccf5"
    signal_path.parent.mkdir(parents=True, exist_ok=True)
    signal_path.write_text(json.dumps(ccf5, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote synthetic dataset under {MOCK_DIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
