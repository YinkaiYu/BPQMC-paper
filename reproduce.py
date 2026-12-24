#!/usr/bin/env python3
"""Self-contained reproduction entry point for BPQMC-paper."""

from __future__ import annotations

import argparse
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent
REPRO_DIR = ROOT / "reproducibility"
if str(REPRO_DIR) not in sys.path:
    sys.path.insert(0, str(REPRO_DIR))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode",
        choices=["plot", "ed", "check", "all"],
        default="plot",
        help="Workflow stage to execute (default: plot)",
    )
    parser.add_argument(
        "--output",
        type=pathlib.Path,
        default=ROOT / "figures",
        help="Output directory for generated figures (default: figures/)",
    )
    parser.add_argument(
        "--bpqmc-root",
        type=pathlib.Path,
        default=None,
        help="Optional path to a local BPQMC solver checkout for live cross-checks",
    )
    args = parser.parse_args()

    if args.mode in ("check", "all"):
        import ed_checks
        rc = ed_checks.validate_data_dir(REPRO_DIR / "data")
        if rc != 0:
            return rc

    if args.mode in ("ed", "all"):
        import ed_checks
        rc = ed_checks.run_ed_suite(bpqmc_root=args.bpqmc_root)
        if rc != 0:
            return rc

    if args.mode in ("plot", "all"):
        import plot_figures
        rc = plot_figures.build_all_figures(
            data_dir=REPRO_DIR / "data",
            out_dir=args.output,
        )
        if rc != 0:
            return rc

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
