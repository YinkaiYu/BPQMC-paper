# Interactive Markdown Review

Synchronized, KaTeX-rendered Markdown mirrors (`review/main.md` and, when
present, `review/SM.md`) of the canonical LaTeX sources (`main.tex`, `SM.tex`).

## Rules

1. **LaTeX is canonical.** Edit `main.tex` / `SM.tex` first, rebuild
   `pdf/main.pdf`, and regenerate mirrors with `python scripts/sync-review.py`.
2. **Binary diff highlights.** Unchanged blocks render as plain text; changed
   blocks relative to the Git baseline (`main` on feature branches, or
   `arxiv-v1` / `--base <ref>` on `main`) render in a single soft blue
   `> [!NOTE]` box.
3. **Standard KaTeX only.** Never copy custom TeX macros into `review/*.md`.
