#!/usr/bin/env python3
"""Fast cross-session orientation and workspace health dashboard for BPQMC-paper.

Run at the start of any new conversation or multi-agent check-in:
    python3 scripts/project-status.py
"""
from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def _git(*args: str) -> str:
    run = subprocess.run(
        ["git", *args], cwd=ROOT, capture_output=True, text=True, check=False
    )
    return run.stdout.rstrip("\r\n") if run.returncode == 0 else ""


def _classify_lane(rel_path: str) -> str:
    if rel_path in {"main.tex", "SM.tex", "references.bib"} or rel_path.startswith("review/"):
        return "manuscript_review"
    if rel_path == "reproducibility/plot_figures.py" or rel_path.startswith("figures/"):
        return "figures_plotting"
    if rel_path.startswith("reproducibility/"):
        return "data_reproducibility"
    return "docs_infra"


def main() -> int:
    branch = _git("rev-parse", "--abbrev-ref", "HEAD") or "unknown"
    head = _git("log", "-1", "--format=%h (%cr) %s") or "unknown"
    tags = _git("tag", "-l", "review-r*")
    review_tags = sorted(
        [t for t in tags.splitlines() if re.fullmatch(r"review-r\d+", t)],
        key=lambda s: int(s.split("-r")[1]),
    )
    latest_tag = review_tags[-1] if review_tags else "none"

    print("=== BPQMC-paper Session Dashboard ===")
    print(f"Branch / HEAD       : {branch} @ {head}")
    print(f"Latest review tag   : {latest_tag}")

    dirty_lines = [ln for ln in _git("status", "--porcelain", "--untracked-files=all").splitlines() if ln.strip()]
    if not dirty_lines:
        print("Working tree        : CLEAN (no concurrent uncommitted edits detected)")
    else:
        lanes: dict[str, list[str]] = {}
        for ln in dirty_lines:
            rel = ln[3:].strip()
            lanes.setdefault(_classify_lane(rel), []).append(f"{ln[:2]} {rel}")
        print(f"Working tree        : {len(dirty_lines)} modified/untracked file(s) — check concurrent session lanes!")
        for lane, items in sorted(lanes.items()):
            print(f"  [{lane}] ({len(items)}): {', '.join(items[:6])}{' ...' if len(items) > 6 else ''}")

    bib_path = ROOT / "references.bib"
    bib_count = len(re.findall(r"@\w+\{([^,\s]+)", bib_path.read_text(encoding="utf-8"))) if bib_path.is_file() else 0
    figs = sorted(p.name for p in (ROOT / "figures").glob("*.pdf"))
    manifest_path = ROOT / "reproducibility" / "data" / "manifest.json"
    ds_count = len(json.loads(manifest_path.read_text(encoding="utf-8")).get("datasets", {})) if manifest_path.is_file() else 0
    print(f"Assets              : {len(figs)} figure PDFs ({', '.join(figs)}), {ds_count} curated datasets, {bib_count} BibTeX entries")

    state_path = ROOT / "research" / "PROJECT_STATE.md"
    if state_path.is_file():
        print("\n=== Active Data & Campaign Ledger (from research/PROJECT_STATE.md) ===")
        in_ledger = False
        for line in state_path.read_text(encoding="utf-8").splitlines():
            if line.startswith("## 3. Active Data"):
                in_ledger = True
                continue
            if in_ledger and line.startswith("## "):
                break
            if in_ledger and line.startswith("|"):
                print(" ", line)

    local_ops = ROOT / "research" / "local" / "hpc-operations.md"
    print(f"\nLocal HPC guide     : {'PRESENT (research/local/hpc-operations.md)' if local_ops.is_file() else 'absent'}")
    print("Next orientation    : Read research/PROJECT_STATE.md (and relevant .agents/skills/*/SKILL.md).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
