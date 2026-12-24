---
name: bpqmc-prl-revision
description: >-
  Research, draft, and revise the BPQMC PRL manuscript and lecture-note
  Supplemental Material with canonical U1/U2 notation, complete rank-1/rank-2
  and TRS (Theta^2 = +I) proofs, verified citations, and synchronized KaTeX
  review mirrors.
metadata:
  compatibility: antigravity codex opencode
---

# BPQMC Manuscript Revision

Use this project-level skill together with the global `physics-prl-writing`
skill and repository `AGENTS.md` when drafting, auditing, or revising `main.tex`,
`SM.tex`, `figures/`, `references.bib`, and `review/`.

## Canonical BPQMC Physics & Notation Contract

- **Operators and parameters:**
  - Two bosonic flavors $\hat a_i, \hat b_i$ ($\hat n_{a,i} = \hat a_i^\dagger \hat a_i$, $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$), per-flavor particle number $N_b$ ($N_a = N_b$ in TRS-paired rank-2 states).
  - Canonical Hamiltonian:
    $$\hat H = t\sum_{\langle ij\rangle}\left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1\sum_i\left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2\sum_i\left(\hat n_{a,i} + \hat n_{b,i}\right)^2,$$
    with $t > 0$ (frustrated hopping), $U_1 \ge 0$ (repulsive relative-density channel), and $U_2 \le 0$ (attractive total-density channel).
  - **Legacy conversion rule:** Legacy `RU1`/`RU2` cross-references (`RU2 -> U1 >= 0`, `RU1 -> U2 <= 0`) belong strictly in `docs/notation.md` and `reproducibility/README.md`, never in `main.tex` or `SM.tex`.
- **Positioning relative to BAFQMC (`arXiv:2610.31541`):**
  - Present BPQMC and BAFQMC respectfully as complementary auxiliary-field frameworks.
  - Highlight BPQMC's independent breakthroughs: (1) fixed-particle-number zero-temperature projection bypassing grand-canonical thermal trace-convergence chemical-potential bounds ($\mu < \varepsilon_{\min}$), and (2) rank-1/rank-2 trial states reducing per-slice complexity from $O(N^3)$ to $O(N^2)$ and enabling $60\times 60$ triangular and $36\times 36\times 3$ kagome simulations.

## Strict 3-Tier Boundary & Self-Contained PRL Craft

1. **Bold, Concise, Caveat-Free Title:** State the breakthrough and physical scope with quiet authority, avoiding bloat, qualifiers, or hype.
2. **Narrative Curation Over Source-Collage:** Architect `main.tex` and `SM.tex` from first principles around a cohesive PRL story rather than stitching raw slides or notes together. Selectively omit tangential exploratory items, and proactively synthesize clean analytical mechanisms (such as droplet scaling balances and flat-band localization proofs) whenever they clarify the physics.
3. **Strict 3-Tier Separation:**
   - **`main.tex`:** 100% self-contained PRL Letter ($\le 3750$ equivalent words). A reader reading only `main.tex` must grasp the full logical arc, intuitive BPQMC algorithm, TRS criterion, triangular droplet scaling mechanism, and kagome flat-band collapse without flipping to the SM. Keep out extended algebra, secondary tables, and internal provenance.
   - **`SM.tex`:** Purely public-facing lecture-note derivations in the exact same notation with zero skipped intermediate steps, zero legacy-repo names (`code_BPQMC`, `RU1`/`RU2`), zero HPC paths, and zero internal collaboration remarks.
   - **`docs/` & `research/`:** Repository documentation, legacy cross-references, sanitized HPC inventories, and literature audits (`research/local/` is gitignored).
4. **Narrative-First Introduction & Referee-Aware Citations:**
   - Every sentence in the Introduction must advance a smooth, persuasive physics story leading to BPQMC. Never let literature review stall the narrative.
   - Weave concise, well-organized multi-citation clusters covering all relevant referee communities (sign-problem theory & mitigation, bosonic WLQMC/SSE/AFQMC/PQMC, frustrated optical lattices, quantum droplets & supersolids, kagome flat bands & pair superfluidity / charge-$4e$, and tensor-network / VMC competitors) into the story sentences.
5. **Standard KaTeX-Compatible LaTeX Only:**
   - Never define or use custom shorthand macros (`\ii`, `\ee`, `\dd`, `\mc`, `\bb`, `\hc`, `\trans`, `\Tr`, `\diag`, `\avg`, `\braket`, `\bm`, `\Eq`, `\Fig`, etc.) in `main.tex` or `SM.tex`. Write standard LaTeX directly (`\mathrm{i}`, `\mathrm{d}`, `e^{...}`, `\mathcal{...}`, `\boldsymbol{...}`, `\langle ... \rangle`, `^\dagger`, `^{\mathsf{T}}`, `\operatorname{Tr}`, `\operatorname{diag}`, `Eq.~\eqref{...}`, `Fig.~\ref{...}`).
6. **Confident Positive Prose:**
   - Zero `"not X, but Y"` / `"不是……而是……"` sentences, minimal semicolons/colons, zero invented jargon or AI slop, and zero private-context leakage.
7. **Bibliographic Integrity & Public Hygiene:**
   - Verify every `\cite{}` via CrossRef/arXiv/publisher APIs and log in `local_reference_pdfs/cache-manifest.tsv`, recording `unavailable_paywalled` honestly for paywalled originals without substitution.
   - Zero private usernames, SSH aliases, or cluster paths in tracked files. Run `build-manuscript`, `count-prl-words`, and `build-diffs` sequentially, then `python scripts/sync-review.py`.
