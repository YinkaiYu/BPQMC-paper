# Manuscript Maintenance

The Letter and Supplemental Material compile together from
[`main.tex`](../main.tex), [`SM.tex`](../SM.tex), [`references.bib`](../references.bib),
and [`figures/`](../figures/).

## Build

Compile in Linux or WSL with TeX Live (`latexmk`, `pdflatex`, `bibtex`, REVTeX
4.2, and standard math/graphics packages).

From Linux/WSL:

```bash
bash scripts/build-manuscript.sh
```

From Windows PowerShell:

```powershell
.\scripts\build-manuscript.ps1
```

The output PDF is `pdf/main.pdf` and intermediates reside in `.build/` (both
gitignored). Because `build-manuscript`, `count-prl-words`, and `build-diffs`
share `.build/`, run them sequentially rather than in parallel.

## Word Count & Interactive Review

Measure the APS PRL equivalent word count (target $\le 3750$ words for the main
text, excluding abstract, acknowledgments, references, and SM):

```bash
python3 scripts/count-prl-words.py
```

Refresh the synchronized KaTeX review mirrors (`review/main.md` and
`review/SM.md`) after `main.tex` / `SM.tex` compile cleanly:

```bash
python3 scripts/sync-review.py
```

## Comparison Diffs

When `latexpand` and `latexdiff` are installed, generate round and cumulative
diff PDFs with:

```bash
bash scripts/build-diffs.sh
```

If `latexpand` or `latexdiff` is absent from the WSL TeX installation,
`scripts/build-diff.sh` exits with a clear diagnostic while normal builds,
word counts, and `sync-review.py` remain unaffected.

## Official Overleaf Synchronization

Export a verified self-contained `.zip` archive (`main.tex`, `SM.tex`,
`references.bib`, and all 15 `figures/*.pdf`) or perform three-way
bidirectional Git Bridge synchronization (`pull` / `push` once Git integration
is enabled on a subscribed Overleaf account):

```bash
python3 scripts/sync-overleaf.py export-zip .build/BPQMC_paper.zip --verify-compile
python3 scripts/sync-overleaf.py pull --git-url https://git.overleaf.com/<project_id>
python3 scripts/sync-overleaf.py push --git-url https://git.overleaf.com/<project_id>
```
