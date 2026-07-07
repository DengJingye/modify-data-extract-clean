"""Minimal pyccf5-compatible reader for the synthetic example dataset."""

from __future__ import annotations

import json
from pathlib import Path


class MockCCF5:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.data = json.loads(self.path.read_text(encoding="utf-8"))

    def get_read_ids(self):
        ids = sorted(self.data["reads"])
        return ids, len(ids)

    def get_read(self, read_id, aux="all"):
        return dict(self.data["reads"][read_id])

    def close(self):
        return None


def Open(path, mode="r", DEBUG=0):
    if mode != "r":
        raise ValueError("mock pyccf5 only supports read mode")
    return MockCCF5(path)
