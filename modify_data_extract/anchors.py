"""Anchor matching and insert sequence helpers."""

from __future__ import annotations

from dataclasses import dataclass


FIXED_A = "TAGACGTCCACTTTAATTCC"
FIXED_B = "ACAATTCTGTCCCGTCGCCGCTAAATATTCAAACG"


@dataclass(frozen=True)
class AnchorHit:
    start: int
    end: int
    mismatches: int
    observed: str


@dataclass(frozen=True)
class RegionHit:
    orientation: str
    left: AnchorHit
    right: AnchorHit
    score: int
    insert_start: int
    insert_end: int
    insert_len: int


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def hamming_hits(seq: str, pattern: str, max_mismatch: int) -> list[AnchorHit]:
    hits: list[AnchorHit] = []
    n = len(pattern)
    if len(seq) < n:
        return hits
    for start in range(0, len(seq) - n + 1):
        window = seq[start : start + n]
        mismatches = sum(a != b for a, b in zip(window, pattern))
        if mismatches <= max_mismatch:
            hits.append(AnchorHit(start, start + n, mismatches, window))
    return hits


def find_regions(
    seq: str,
    a_max_mismatch: int,
    b_max_mismatch: int,
    min_insert_len: int,
    max_insert_len: int,
) -> list[RegionHit]:
    seq = seq.upper()
    candidates: list[RegionHit] = []
    orientations = [
        ("fwd", FIXED_A, FIXED_B, a_max_mismatch, b_max_mismatch),
        ("rev", revcomp(FIXED_B), revcomp(FIXED_A), b_max_mismatch, a_max_mismatch),
    ]
    for orientation, left_pattern, right_pattern, left_mm, right_mm in orientations:
        left_hits = hamming_hits(seq, left_pattern, left_mm)
        right_hits = hamming_hits(seq, right_pattern, right_mm)
        for left in left_hits:
            for right in right_hits:
                if left.end > right.start:
                    continue
                insert_len = right.start - left.end
                if insert_len < min_insert_len:
                    continue
                if max_insert_len > 0 and insert_len > max_insert_len:
                    continue
                candidates.append(
                    RegionHit(
                        orientation=orientation,
                        left=left,
                        right=right,
                        score=left.mismatches + right.mismatches,
                        insert_start=left.end,
                        insert_end=right.start,
                        insert_len=insert_len,
                    )
                )
    return sorted(candidates, key=lambda h: (h.score, h.insert_len, h.insert_start))


def canonical_insert(seq: str, hit: RegionHit) -> tuple[str, str]:
    read_insert = seq[hit.insert_start : hit.insert_end].upper()
    if hit.orientation == "fwd":
        return read_insert, read_insert
    return read_insert, revcomp(read_insert)


def split_insert(canonical_seq: str, left_len: int, right_len: int) -> tuple[str, str, str]:
    left = canonical_seq[:left_len]
    right = canonical_seq[-right_len:] if right_len > 0 else ""
    middle_end = len(canonical_seq) - right_len if right_len > 0 else len(canonical_seq)
    middle = canonical_seq[left_len:middle_end]
    return left, middle, right
