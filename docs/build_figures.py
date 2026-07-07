#!/usr/bin/env python3
"""Build manual figures with matplotlib."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "modify_data_extract_mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


ASSETS = Path(__file__).resolve().parent / "assets"


def box(ax, xy, wh, text, fc="#F7F9FB", ec="#2F4858", fontsize=10, weight="normal"):
    patch = FancyBboxPatch(
        xy,
        wh[0],
        wh[1],
        boxstyle="round,pad=0.02,rounding_size=0.025",
        linewidth=1.4,
        edgecolor=ec,
        facecolor=fc,
    )
    ax.add_patch(patch)
    ax.text(
        xy[0] + wh[0] / 2,
        xy[1] + wh[1] / 2,
        text,
        ha="center",
        va="center",
        fontsize=fontsize,
        fontweight=weight,
        color="#1F2933",
        linespacing=1.25,
    )
    return patch


def arrow(ax, start, end, color="#536B78", lw=1.5):
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=15,
            linewidth=lw,
            color=color,
            shrinkA=7,
            shrinkB=7,
        )
    )


def base_ax(title):
    fig, ax = plt.subplots(figsize=(13, 7.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.04, 0.94, title, fontsize=20, fontweight="bold", color="#102A43")
    ax.text(0.04, 0.895, "modify-data-extract", fontsize=11, color="#627D98")
    return fig, ax


def system_architecture():
    fig, ax = base_ax("System Architecture")
    colors = {
        "input": "#E8F3F1",
        "core": "#FFF7E6",
        "output": "#EEF2FF",
        "qc": "#FDECEF",
    }

    box(ax, (0.05, 0.58), (0.22, 0.13), "Sequence BAM\nread sequence + MM/ML", colors["input"])
    box(ax, (0.05, 0.40), (0.22, 0.13), "Movetable BAM\nMV tag", colors["input"])
    box(ax, (0.05, 0.22), (0.22, 0.13), "CCF5 signal\nraw current", colors["input"])

    box(ax, (0.37, 0.68), (0.25, 0.12), "CLI parameter parser\nstem, paths, thresholds", colors["core"])
    box(ax, (0.37, 0.50), (0.25, 0.12), "Anchor matcher\nHamming A/B search", colors["core"])
    box(ax, (0.37, 0.32), (0.25, 0.12), "Signal aligner\nbase -> move -> signal", colors["core"])
    box(ax, (0.37, 0.14), (0.25, 0.12), "Extraction writer\nJSONL / TSV / FASTA", colors["core"])

    box(ax, (0.72, 0.61), (0.23, 0.11), "records.jsonl\nsequence + signal + MV", colors["output"])
    box(ax, (0.72, 0.45), (0.23, 0.11), "matched_reads.tsv\ncoordinates + status", colors["output"])
    box(ax, (0.72, 0.29), (0.23, 0.11), "run reports\nsingle + batch JSON", colors["output"])
    box(ax, (0.72, 0.13), (0.23, 0.11), "QC validation\nextract rate + MM/ML", colors["qc"])

    for y in (0.645, 0.465, 0.285):
        arrow(ax, (0.27, y), (0.37, 0.56 if y > 0.5 else 0.38 if y > 0.35 else 0.20))
    arrow(ax, (0.495, 0.68), (0.495, 0.62))
    arrow(ax, (0.495, 0.50), (0.495, 0.44))
    arrow(ax, (0.495, 0.32), (0.495, 0.26))
    arrow(ax, (0.62, 0.20), (0.72, 0.665))
    arrow(ax, (0.62, 0.20), (0.72, 0.505))
    arrow(ax, (0.62, 0.20), (0.72, 0.345))
    arrow(ax, (0.835, 0.29), (0.835, 0.24))

    fig.savefig(ASSETS / "system_architecture.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def processing_workflow():
    fig, ax = base_ax("Processing Workflow")
    steps = [
        ("1", "Read sequence BAM\nscan query sequence"),
        ("2", "Find fixed anchors\nA/B Hamming match"),
        ("3", "Select insert\n14nt + mod + 14nt"),
        ("4", "Load MV tag\nbase coordinate map"),
        ("5", "Decode CCF5 signal\nphysical current values"),
        ("6", "Write outputs\nJSONL, TSV, FASTA, report"),
    ]
    xs = [0.05, 0.37, 0.69, 0.05, 0.37, 0.69]
    ys = [0.58, 0.58, 0.58, 0.25, 0.25, 0.25]
    for (num, text), x, y in zip(steps, xs, ys):
        box(ax, (x, y), (0.24, 0.16), f"{num}\n{text}", "#F8FAFC", "#31572C", fontsize=10, weight="bold")

    arrow(ax, (0.29, 0.66), (0.37, 0.66), "#31572C")
    arrow(ax, (0.61, 0.66), (0.69, 0.66), "#31572C")
    arrow(ax, (0.81, 0.58), (0.17, 0.41), "#31572C")
    arrow(ax, (0.29, 0.33), (0.37, 0.33), "#31572C")
    arrow(ax, (0.61, 0.33), (0.69, 0.33), "#31572C")

    ax.text(
        0.05,
        0.12,
        "Coordinate rule: read insert coordinates are converted to move coordinates by MV, then to signal samples by inferred samples-per-move.",
        fontsize=11,
        color="#334E68",
    )
    fig.savefig(ASSETS / "processing_workflow.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def result_validation():
    fig, ax = base_ax("Result Validation")
    box(ax, (0.05, 0.58), (0.25, 0.14), "matched_reads.tsv\ninsert_start + target offset", "#EEF2FF")
    box(ax, (0.05, 0.30), (0.25, 0.14), "original BAM\nquery sequence + MM/ML", "#EEF2FF")
    box(ax, (0.39, 0.58), (0.25, 0.14), "Target C coordinate\ninsert_start + 14", "#FFF7E6")
    box(ax, (0.39, 0.30), (0.25, 0.14), "Parse C+m calls\nMM delta over C ordinal", "#FFF7E6")
    box(ax, (0.72, 0.58), (0.23, 0.14), "per_read_scores.tsv\ntarget_c_ordinal + ML", "#E8F3F1")
    box(ax, (0.72, 0.30), (0.23, 0.14), "summary.json\ncalled rate + ML stats", "#FDECEF")

    arrow(ax, (0.30, 0.65), (0.39, 0.65))
    arrow(ax, (0.30, 0.37), (0.39, 0.37))
    arrow(ax, (0.52, 0.58), (0.52, 0.44))
    arrow(ax, (0.64, 0.65), (0.72, 0.65))
    arrow(ax, (0.64, 0.37), (0.72, 0.37))
    arrow(ax, (0.835, 0.58), (0.835, 0.44))

    ax.text(
        0.05,
        0.15,
        "Validation focus: confirm that the extracted central C is listed in MM:Z:C+m and retrieve the corresponding ML:B:C score.",
        fontsize=11,
        color="#334E68",
    )
    fig.savefig(ASSETS / "result_validation.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ASSETS.mkdir(parents=True, exist_ok=True)
    system_architecture()
    processing_workflow()
    result_validation()


if __name__ == "__main__":
    main()
