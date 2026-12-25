#!/usr/bin/env python3
"""Bidirectional official Overleaf sync & verified zip packager for BPQMC-paper.

Supports two workflows for official Overleaf (www.overleaf.com / cn.overleaf.com):
  1. ``--export-zip PATH``: Package the self-contained 18-file manuscript archive
     (``main.tex``, ``SM.tex``, ``references.bib``, and all 15 ``figures/*.pdf``)
     and optionally verify out-of-tree TeX Live compilation with ``--verify-compile``.
  2. Native Overleaf Git Bridge three-way sync (once Git integration is enabled on
     a subscribed Overleaf owner/collaborator account):
       - ``python3 scripts/sync-overleaf.py pull --git-url https://git.overleaf.com/<project_id>``
         fetches collaborator edits to ``main.tex``, ``SM.tex``, and ``references.bib``
         and merges them cleanly via three-way ``git merge-file`` against the last
         synced snapshot without touching local ``reproducibility/``, ``scripts/``,
         or ``research/`` files.
       - ``python3 scripts/sync-overleaf.py push --git-url https://git.overleaf.com/<project_id>``
         pushes the latest local ``main.tex``, ``SM.tex``, ``references.bib``, and
         ``figures/*.pdf`` to the Overleaf Git Bridge repository.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SYNC_FILES = ("main.tex", "SM.tex", "references.bib")
STATE_DIR = ROOT / ".build" / "overleaf_sync_base"


def collect_manuscript_files(repo: Path = ROOT) -> list[str]:
    """Return forward-slash relative paths of all Overleaf manuscript files."""
    figs = sorted(p.relative_to(repo).as_posix() for p in (repo / "figures").glob("*.pdf"))
    files = list(SYNC_FILES) + figs
    for rel in files:
        if not (repo / rel).is_file():
            raise FileNotFoundError(f"Missing manuscript asset: {repo / rel}")
    return files


def export_zip(zip_path: Path, verify_compile: bool = False) -> Path:
    """Create a clean forward-slash Overleaf zip archive and optionally test-compile it."""
    files = collect_manuscript_files(ROOT)
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for rel in files:
            zf.write(ROOT / rel, arcname=rel)

    if verify_compile:
        env = os.environ.copy()
        tl_bin = Path.home() / "texlive" / "2026" / "bin" / "x86_64-linux"
        if tl_bin.is_dir():
            env["PATH"] = f"{tl_bin}:{env.get('PATH', '')}"
        with tempfile.TemporaryDirectory() as tmp:
            with zipfile.ZipFile(zip_path, "r") as zf:
                zf.extractall(tmp)
            for cmd in (
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
                ["bibtex", "main"],
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "main.tex"],
            ):
                subprocess.run(cmd, cwd=tmp, env=env, check=True, stdout=subprocess.DEVNULL)
    return zip_path


def _clone_overleaf_git(git_url: str, dest: Path) -> None:
    subprocess.run(["git", "clone", "--depth", "1", git_url, str(dest)], check=True)


def pull_from_overleaf(git_url: str) -> int:
    """Three-way merge collaborator text edits from Overleaf Git Bridge into local repo."""
    STATE_DIR.mkdir(parents=True, exist_ok=True)
    conflicts = 0
    with tempfile.TemporaryDirectory() as tmp:
        ol_dir = Path(tmp) / "overleaf"
        _clone_overleaf_git(git_url, ol_dir)
        for rel in SYNC_FILES:
            remote_file = ol_dir / rel
            local_file = ROOT / rel
            base_file = STATE_DIR / rel
            if not remote_file.is_file():
                continue
            if not base_file.is_file():
                base_file.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(local_file, base_file)
            res = subprocess.run(
                ["git", "merge-file", str(local_file), str(base_file), str(remote_file)],
                check=False,
            )
            if res.returncode != 0:
                print(f"[sync-overleaf] Conflict markers placed in {rel}; resolve before pushing.")
                conflicts += 1
            else:
                shutil.copy2(remote_file, base_file)
                print(f"[sync-overleaf] Merged {rel} cleanly.")
    return 1 if conflicts else 0


def push_to_overleaf(git_url: str, message: str) -> int:
    """Push local manuscript TeX, BibTeX, and figure PDFs to Overleaf Git Bridge."""
    files = collect_manuscript_files(ROOT)
    STATE_DIR.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        ol_dir = Path(tmp) / "overleaf"
        _clone_overleaf_git(git_url, ol_dir)
        ol_figs = ol_dir / "figures"
        if ol_figs.is_dir():
            for old_pdf in ol_figs.glob("*.pdf"):
                if f"figures/{old_pdf.name}" not in files:
                    old_pdf.unlink()
        for rel in files:
            dst = ol_dir / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / rel, dst)
        subprocess.run(["git", "add", "-A"], cwd=ol_dir, check=True)
        diff = subprocess.run(["git", "status", "--porcelain"], cwd=ol_dir, capture_output=True, text=True, check=True)
        if not diff.stdout.strip():
            print("[sync-overleaf] Overleaf Git Bridge is already up to date.")
        else:
            subprocess.run(["git", "commit", "-m", message], cwd=ol_dir, check=True)
            subprocess.run(["git", "push", "origin", "HEAD"], cwd=ol_dir, check=True)
            print("[sync-overleaf] Pushed latest manuscript and figures to Overleaf.")
        for rel in SYNC_FILES:
            base_file = STATE_DIR / rel
            base_file.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / rel, base_file)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_zip = sub.add_parser("export-zip", help="Build self-contained Overleaf project zip")
    p_zip.add_argument("output", type=Path, help="Destination .zip path")
    p_zip.add_argument("--verify-compile", action="store_true", help="Test-compile archive in an isolated temp dir")

    p_pull = sub.add_parser("pull", help="Three-way pull collaborator edits from Overleaf Git Bridge")
    p_pull.add_argument("--git-url", default=os.environ.get("OVERLEAF_GIT_URL", ""), help="https://git.overleaf.com/<id>")

    p_push = sub.add_parser("push", help="Push local TeX, BibTeX, and figures/*.pdf to Overleaf Git Bridge")
    p_push.add_argument("--git-url", default=os.environ.get("OVERLEAF_GIT_URL", ""), help="https://git.overleaf.com/<id>")
    p_push.add_argument("-m", "--message", default="Sync manuscript and figures from BPQMC-paper", help="Commit message")

    args = parser.parse_args()
    if args.cmd == "export-zip":
        out = export_zip(args.output, verify_compile=args.verify_compile)
        print(f"[sync-overleaf] Wrote {out} ({out.stat().st_size} bytes)")
        return 0
    if not args.git_url:
        raise SystemExit("Provide --git-url https://git.overleaf.com/<project_id> or set OVERLEAF_GIT_URL.")
    if args.cmd == "pull":
        return pull_from_overleaf(args.git_url)
    return push_to_overleaf(args.git_url, args.message)


if __name__ == "__main__":
    raise SystemExit(main())
