"""Command line interface for modify-data-extract."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .extractor import ExtractConfig, resolve_inputs, run_stem


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Extract anchor-delimited insert slices and aligned signal/movetable records. "
            "The output sequence is insert-only: 14nt randomer + modified region + 14nt randomer."
        )
    )
    parser.add_argument("--stem", default="", help="File stem shared by sequence BAM, movetable BAM and CCF5.")
    parser.add_argument("--out-root", type=Path, required=True, help="Root containing 5mC/bam and MOVETABLE.")
    parser.add_argument("--signal-dir", type=Path, required=True, help="Directory containing <stem>.ccf5 files.")
    parser.add_argument("--pyccf5-path", type=Path, required=True, help="Local directory that makes pyccf5 importable.")
    parser.add_argument("--seq-bam", type=Path, default=None, help="Override sequence BAM for a single-stem run.")
    parser.add_argument("--movetable-bam", type=Path, default=None, help="Override movetable BAM for a single-stem run.")
    parser.add_argument("--ccf5", type=Path, default=None, help="Override CCF5 path for a single-stem run.")
    parser.add_argument("--out-dir", type=Path, default=Path("results/extract"), help="Output directory.")
    parser.add_argument("--max-reads", type=int, default=200, help="Inspect at most this many sequence reads; <=0 means all.")
    parser.add_argument("--max-matches", type=int, default=5, help="Stop after this many matched reads; <=0 means no limit.")
    parser.add_argument("--a-max-mismatch", type=int, default=3, help="Max Hamming mismatches on fixed anchor A.")
    parser.add_argument("--b-max-mismatch", type=int, default=5, help="Max Hamming mismatches on fixed anchor B.")
    parser.add_argument("--min-insert-len", type=int, default=29, help="Minimum insert length between anchors.")
    parser.add_argument("--max-insert-len", type=int, default=0, help="Maximum insert length; <=0 disables this filter.")
    parser.add_argument("--left-randomer-len", type=int, default=14)
    parser.add_argument("--right-randomer-len", type=int, default=14)
    parser.add_argument("--modified-region", default="", help="Expected modified-region sequence, for example CG.")
    parser.add_argument(
        "--signal-samples-per-move",
        type=int,
        default=0,
        help="Override samples per movetable step; default infers from CCF5 signal length.",
    )
    parser.add_argument(
        "--all-stems",
        action="store_true",
        help="Process every *.ccf5 under --signal-dir; write one output subdirectory per stem.",
    )
    parser.add_argument("--max-stems", type=int, default=0, help="With --all-stems, process only the first N stems.")
    parser.add_argument("--no-progress", action="store_true", help="Disable tqdm progress bar in batch mode.")
    return parser.parse_args(argv)


def config_from_args(args: argparse.Namespace) -> ExtractConfig:
    return ExtractConfig(
        out_root=args.out_root,
        signal_dir=args.signal_dir,
        pyccf5_path=args.pyccf5_path,
        seq_bam=args.seq_bam,
        movetable_bam=args.movetable_bam,
        ccf5=args.ccf5,
        max_reads=args.max_reads,
        max_matches=args.max_matches,
        a_max_mismatch=args.a_max_mismatch,
        b_max_mismatch=args.b_max_mismatch,
        min_insert_len=args.min_insert_len,
        max_insert_len=args.max_insert_len,
        left_randomer_len=args.left_randomer_len,
        right_randomer_len=args.right_randomer_len,
        modified_region=args.modified_region,
        signal_samples_per_move=args.signal_samples_per_move,
    )


def run_batch(args: argparse.Namespace, config: ExtractConfig) -> int:
    stems = sorted({path.stem for path in args.signal_dir.glob("*.ccf5")})
    if args.max_stems > 0:
        stems = stems[: args.max_stems]
    args.out_dir.mkdir(parents=True, exist_ok=True)

    batch_reports: list[dict] = []
    skipped: list[dict] = []
    stem_iter = stems
    if not args.no_progress:
        try:
            from tqdm import tqdm  # type: ignore

            stem_iter = tqdm(stems, desc="batch tiles", unit="tile", file=sys.stderr, mininterval=1.0)
        except ImportError:
            stem_iter = stems

    for stem in stem_iter:
        seq_bam, movetable_bam, ccf5_path = resolve_inputs(stem, config, allow_ccf5_override=False)
        if not seq_bam.exists() or not movetable_bam.exists() or not ccf5_path.exists():
            skipped.append(
                {
                    "stem": stem,
                    "seq_bam": str(seq_bam),
                    "movetable_bam": str(movetable_bam),
                    "ccf5": str(ccf5_path),
                    "reason": "missing_input",
                }
            )
            continue

        try:
            batch_reports.append(
                run_stem(stem, config, args.out_dir / stem, quiet=True, allow_ccf5_override=False)
            )
        except Exception as exc:
            skipped.append({"stem": stem, "reason": f"{type(exc).__name__}:{exc}"})

    master = {
        "out_dir": str(args.out_dir),
        "stems_requested": len(stems),
        "stems_ok": len(batch_reports),
        "stems_skipped": len(skipped),
        "per_stem": batch_reports,
        "skipped": skipped,
    }
    (args.out_dir / "batch_run_report.json").write_text(json.dumps(master, indent=2) + "\n")
    print(json.dumps(master, indent=2))
    return 0 if batch_reports else 1


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    config = config_from_args(args)
    if args.all_stems:
        return run_batch(args, config)
    if not args.stem and args.seq_bam is None:
        raise SystemExit("--stem is required unless --seq-bam/--movetable-bam/--ccf5 overrides are provided")
    stem = args.stem or args.seq_bam.stem
    run_stem(stem, config, args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
