# BPQMC Manuscript Collaboration Guide

This repository contains the Bosonic Projector Quantum Monte Carlo (BPQMC)
manuscript (`main.tex`), Supplemental Material (`SM.tex`), figures, verified
references, research notes, and self-contained reproduction scripts.

## Working In The Repository

- Consult [the repository documentation](docs/README.md) for layout, notation,
  tools, and maintenance workflows.
- Follow `.agents/skills/bpqmc-prl-revision/SKILL.md` (mirrored in
  `.codex/skills/bpqmc-prl-revision/SKILL.md`) together with the global
  `physics-prl-writing` skill for PRL storytelling, theorem minimalism, SM
  lecture-note pedagogy, citation verification, and review synchronization.
- Read `note/README.md` (and `note/AGENTS.md` when present) before editing
  derivations or research notes.
- Use PowerShell for native Windows editing and Git; use Linux/WSL for LaTeX
  builds (`scripts/build-manuscript.sh`), PRL word counts
  (`scripts/count-prl-words.py`), review sync (`scripts/sync-review.py`), and
  scientific verification.

## Canonical Physics & Notation Contract

- **Canonical Hamiltonian everywhere in `BPQMC-paper`:**
  $$\hat H = t \sum_{\langle ij\rangle}\left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2$$
  with $t > 0$ (frustrated hopping on triangular and kagome lattices),
  $U_1 \ge 0$ for the repulsive relative-density channel $(\hat n_{a,i}-\hat n_{b,i})^2$,
  and $U_2 \le 0$ for the attractive total-density channel $(\hat n_{a,i}+\hat n_{b,i})^2$.
- **Legacy cross-reference:** Older internal slides and legacy simulation trees
  often used `RU2` / $U_2^{\mathrm{old}}$ for $(\hat n_a - \hat n_b)^2$ and
  `RU1` / $U_1^{\mathrm{old}}$ for $(\hat n_a + \hat n_b)^2$. Always translate to
  canonical `U1 >= 0` and `U2 <= 0` in manuscript prose, figures, and
  reproducibility docs; see [docs/notation.md](docs/notation.md).

## Public-vs-Internal Separation & HPC Safety

- **Zero private leakage in tracked files:** Never commit private usernames,
  SSH host aliases, internal cluster filesystem paths, raw private notes, or
  third-party PDFs. Keep local operational cluster guides in gitignored
  `research/local/hpc-operations.md` and third-party PDFs in gitignored
  `local_reference_pdfs/`.
- **Remote Slurm safety contract (consult `research/local/hpc-operations.md`
  for connection details):**
  1. Inspect idle cores and queue state before planning any supplementary runs.
  2. Every newly submitted Slurm job **must** carry the `yyk_` job-name prefix
     (`#SBATCH -J yyk_...`).
  3. **Never** cancel, signal, modify, or touch any job whose name does not
     begin with `yyk_`.
- **Self-contained reproduction:** Do not hardcode `../` sibling-checkout paths
  in `reproducibility/` or `reproduce.py`. Rely on `reproducibility/data/` and
  optional CLI flags (such as `--bpqmc-root`) when invoking an external solver.

## Multi-Agent & Multi-Session Coordination

- Assign disjoint file ownership when multiple agents work concurrently (for
  example, separating `research/`/`note/`/`reproducibility/data/` curation from
  `main.tex`/`SM.tex`/`figures/`/`docs/` editing).
- **Run LaTeX builds sequentially:** `scripts/build-manuscript.*`,
  `scripts/count-prl-words.*`, and `scripts/build-diffs.*` share `.build/` and
  must never run in parallel.
- Run `python scripts/sync-review.py` only after TeX edits and `.build/main.aux`
  have settled.

## Scientific Reasoning And Writing

- Write for a broad physics readership with smooth precedent--gap--advance
  storytelling. Keep `main.tex` concise ($\le 3750$ APS PRL equivalent words)
  and write `SM.tex` as a clear, step-by-step lecture note in the exact same
  notation with zero skipped intermediate steps.
- **Standard KaTeX-compatible LaTeX only:** Never define or use custom
  shorthand macros (`\ii`, `\ee`, `\dd`, `\mc`, `\bb`, `\hc`, `\trans`, `\Tr`,
  `\diag`, `\avg`, `\braket`, `\bm`, `\Eq`, `\Fig`, etc.) in `main.tex` or
  `SM.tex`. Write standard LaTeX directly (`\mathrm{i}`, `\mathrm{d}`,
  `e^{...}`, `\mathcal{...}`, `\boldsymbol{...}`, `\langle ... \rangle`,
  `^\dagger`, `^{\mathsf{T}}`, `\operatorname{Tr}`, `\operatorname{diag}`,
  `Eq.~\eqref{...}`, `Fig.~\ref{...}`) so KaTeX review mirrors render with
  zero undefined control sequences.
- Use confident, direct positive phrasing. **Prohibited:** `"not X, but Y"` /
  `"不是……而是……"` negation-then-correction patterns, chains of semicolons or
  colons, invented shorthand, defensive asides, and AI slop.
- Verify every BibTeX entry via CrossRef, arXiv, or publisher records, maintain
  `local_reference_pdfs/manuscript/<key>.pdf` and `cache-manifest.tsv`, and
  record `unavailable_paywalled` honestly for paywalled originals without
  substituting another paper.

## Build & Review Commands (Run Sequentially)

```powershell
.\scripts\build-manuscript.ps1
.\scripts\count-prl-words.ps1
.\scripts\build-diffs.ps1
python scripts/sync-review.py
```

Enforce LF line endings across Windows and WSL (`git status --short --untracked-files=all`
must stay clean in both environments).
