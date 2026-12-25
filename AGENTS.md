# BPQMC Manuscript Collaboration Guide

This repository contains the Bosonic Projector Quantum Monte Carlo (BPQMC)
manuscript (`main.tex`), Supplemental Material (`SM.tex`), figures, verified
references, research notes, and self-contained reproduction scripts.

## Session Onboarding & Progressive Disclosure

Every newly opened conversation or agent session should orient itself in 30
seconds without loading unnecessary context:

1. **Author philosophy, live dashboard & feedback ledger first:** Run
   `python3 scripts/project-status.py` and read
   [`research/AUTHOR_PHILOSOPHY.md`](research/AUTHOR_PHILOSOPHY.md) and
   [`research/PROJECT_STATE.md`](research/PROJECT_STATE.md) (plus
   [`research/FEEDBACK_LEDGER.md`](research/FEEDBACK_LEDGER.md) when editing
   prose or figures) for the complete Day-1 author scientific/visual/citation
   constitution, current baseline tag, Figure-to-Dataset-to-Claim matrix, active
   HPC data requests (`REQ-*`), streaming author feedback principles (`FB-*`),
   and companion solver state.
2. **Load only task-relevant skills & guides:**

| Current Task | Load Skill / Document |
|---|---|
| Draft, revise, or audit `main.tex`, `SM.tex`, `references.bib`, or `review/*.md` | [`research/AUTHOR_PHILOSOPHY.md`](research/AUTHOR_PHILOSOPHY.md) + [`.agents/skills/bpqmc-prl-revision/SKILL.md`](.agents/skills/bpqmc-prl-revision/SKILL.md) + [`research/FEEDBACK_LEDGER.md`](research/FEEDBACK_LEDGER.md) + global `physics-prl-writing` |
| Launch/harvest HPC runs, patch `reproducibility/data/`, or update `figures/` | [`.agents/skills/bpqmc-data-figure-loop/SKILL.md`](.agents/skills/bpqmc-data-figure-loop/SKILL.md) + [`reproducibility/README.md`](reproducibility/README.md) |
| Sync manuscript with official Overleaf (`www.overleaf.com` / `cn.overleaf.com`) | `python3 scripts/sync-overleaf.py --help` (`export-zip`, `pull`, `push`) |
| Explore all 32 datasets interactively or check derivations & notation | [`note/atlas.html`](note/atlas.html) (`python3 scripts/build-data-atlas.py`) + [`note/README.md`](note/README.md) + [`docs/notation.md`](docs/notation.md) |
| Connect to remote Slurm cluster or manage `yyk_` jobs *(local only)* | `research/local/hpc-operations.md` *(gitignored)* |

Use PowerShell or WSL for editing and Git; use Linux/WSL for TeX builds, word
counts, review sync, and Python scientific checks.

## Canonical Physics & Notation Contract

- **Canonical Hamiltonian everywhere in `BPQMC-paper`:**
  $$\hat H = t \sum_{\langle ij\rangle}\left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2$$
  with $t > 0$ (frustrated hopping on triangular and kagome lattices),
  $U_1 \ge 0$ for the repulsive relative-density channel $(\hat n_{a,i}-\hat n_{b,i})^2$,
  and $U_2 \le 0$ for the attractive total-density channel $(\hat n_{a,i}+\hat n_{b,i})^2$.
- **Legacy cross-reference:** Older internal slides and legacy simulation trees
  used `RU2` / $U_2^{\mathrm{old}}$ for $(\hat n_a - \hat n_b)^2$ and `RU1` /
  $U_1^{\mathrm{old}}$ for $(\hat n_a + \hat n_b)^2$. Always translate to
  canonical `U1 >= 0` and `U2 <= 0` in manuscript prose, figures, and
  reproducibility docs; see [`docs/notation.md`](docs/notation.md).

## Multi-Session & Multi-Agent Concurrency Protocol

Multiple human-guided conversations and background data agents may work in this
workspace simultaneously. Prevent collisions and context drift by enforcing:

- **Ownership lanes:** Check `python3 scripts/project-status.py` (`git status`)
  before editing. Keep **Data/HPC curation** (`reproducibility/data/`,
  `reproducibility/patch_phase_data.py`, `research/PROJECT_STATE.md`) disjoint
  from **Manuscript prose editing** (`main.tex`, `SM.tex`, `references.bib`,
  `review/*.md`). Coordinate minimal atomic commits on shared figure scripts
  (`reproducibility/plot_figures.py`, `figures/*.pdf`).
- **Cross-session data handoff:** When a manuscript session identifies data to
  rerun, add, or drop, log a `REQ-*` row in `research/PROJECT_STATE.md` so any
  HPC/data session can execute and harvest it into `reproducibility/data/`
  with full provenance in `reproducibility/data/manifest.json`.
- **Streaming author feedback & cold-reader gate:** Whenever the author streams
  inline or chat comments while work is in progress, immediately log each point
  in [`research/FEEDBACK_LEDGER.md`](research/FEEDBACK_LEDGER.md), generalize
  it into a manuscript-wide reader-first principle (avoiding recency-biased
  point patches), and pass the Two-Pass Completeness + Stranger-Physicist
  Cold-Reader Gate before delivering (ensuring zero dropped early points and
  zero prompt-appeasing phrasing in manuscript prose).
- **Locked sequential TeX builds:** `scripts/build-manuscript.*`,
  `scripts/count-prl-words.*`, and `scripts/build-diffs.*` share `.build/`
  (protected by `.build/.build.lock`); run them sequentially and invoke
  `python3 scripts/sync-review.py --check-zh` only after `.build/main.aux` has
  settled.

## Public-vs-Internal Separation & HPC Safety

- **Zero private leakage in tracked files:** Never commit private usernames,
  SSH host aliases, internal cluster filesystem paths, raw private notes, or
  third-party PDFs. Keep local cluster operations in gitignored
  `research/local/hpc-operations.md` and third-party PDFs in gitignored
  `local_reference_pdfs/`.
- **Remote Slurm safety contract:**
  1. Inspect idle cores and queue state before planning supplementary runs, and
     declare explicit finite `#SBATCH -t` walltimes for clean backfill packing.
  2. Every submitted Slurm job **must** carry the `yyk_` job-name prefix
     (`#SBATCH -J yyk_...`).
  3. **Never** cancel, signal, modify, or touch any job whose name does not
     begin with `yyk_`.
- **Self-contained reproduction:** Never hardcode sibling-checkout paths in
  `reproducibility/` or `reproduce.py`; rely on `reproducibility/data/` and
  optional CLI flags (such as `--bpqmc-root`).

## Scientific Reasoning And Writing

- Write for a broad physics readership with smooth precedent--gap--advance
  storytelling. Keep `main.tex` concise ($\le 3750$ APS PRL equivalent words)
  and write `SM.tex` as a step-by-step lecture note in the exact same notation.
- **Standard KaTeX-compatible LaTeX only:** Never define or use custom
  shorthand macros (`\ii`, `\ee`, `\dd`, `\mc`, `\bb`, `\hc`, `\trans`, `\Tr`,
  `\diag`, `\avg`, `\braket`, `\bm`, `\Eq`, `\Fig`, etc.).
- Use confident, direct positive phrasing. **Prohibited:** `"not X, but Y"` /
  `"不是……而是……"` reversals, chains of semicolons or colons, invented
  shorthand, defensive asides, and AI slop.
- Verify every BibTeX entry via CrossRef, arXiv, or publisher records and keep
  `local_reference_pdfs/cache-manifest.tsv` accurate (`unavailable_paywalled`
  recorded honestly without substitution).

## Build & Verification Commands (Run Sequentially)

```powershell
python scripts/project-status.py
.\scripts\build-manuscript.ps1
.\scripts\count-prl-words.ps1
python scripts/sync-review.py --check-zh
python scripts/test-manuscript-integrity.py
```

Enforce LF line endings across Windows and WSL (`git status --short --untracked-files=all`
must stay clean in both environments).
