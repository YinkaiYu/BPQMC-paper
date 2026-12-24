# Interactive Markdown Review

Synchronized, KaTeX-rendered Markdown mirrors (`review/main.md`, `review/SM.md`)
and their 1-to-1 Chinese mirrors (`review/main_zh.md`, `review/SM_zh.md`) for
the canonical LaTeX sources (`main.tex`, `SM.tex`).

## Workflow & Modes

1. **LaTeX is canonical.** Edit `main.tex` and `SM.tex` first, compile
   `pdf/main.pdf` sequentially (`scripts/build-manuscript.sh` / `.ps1`), and
   regenerate mirrors with `python scripts/sync-review.py`.
2. **Clean-baseline mode (`--clean` or `--base none`).** When `--clean` is
   passed—or when `--base none` is used or no prior `review-r*` / `arxiv-v1`
   baseline exists (without `--diff-all`)—`sync-review.py` renders plain
   Markdown with zero `> [!NOTE]` `CHANGED` boxes and zero `CHANGED` badges in
   the Review Map.
3. **Incremental round-to-round diff workflow (`review-r1` -> `review-r2` -> ...).**
   Tag each settled review round cleanly on `main` (e.g., `git tag -a review-r1`).
   On subsequent rounds, `sync-review.py` automatically resolves the highest
   integer `review-rN` tag (such as `review-r10 > review-r2 > review-r1`, falling
   back to `arxiv-v1` or `HEAD~1`) and renders unchanged blocks as plain text
   while grouping modified or new blocks into soft blue `> [!NOTE]` boxes with
   a `CHANGED` badge in the Review Map. Pass `--base <ref>` to compare against a
   specific tag or branch.
4. **1-to-1 bilingual mirrors (`main_zh.md`, `SM_zh.md`).** Maintain
   `review/main_zh.md` and `review/SM_zh.md` in strict 1-to-1 parity with
   `review/main.md` and `review/SM.md`: identical section/subsection hierarchy,
   identical `\tag{...}` equation sequence, identical `**FIG. N.**` /
   `**FIG. SN.**` and `**Theorem ...**` counts, and identical citation
   numbers `[...]`. Run `python scripts/sync-review.py --check-zh` (or run
   `sync-review.py` whenever `*_zh.md` files exist) to verify parity, LF line
   endings, balanced `$`/`$$`, and KaTeX parseability.
5. **Standard KaTeX only.** Never define or copy custom TeX shorthand macros
   into `main.tex`, `SM.tex`, or `review/*.md`.
