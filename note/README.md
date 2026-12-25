# Structured Research Notes (`note/`)

This directory contains agent-ready technical digests distilled from all historical handwritten notes, symmetry proofs, slides, posters, and Jupyter notebooks for the Bosonic Projector Quantum Monte Carlo (BPQMC) project.

## Canonical Notation Contract

All documents in `BPQMC-paper/note/` use the **canonical Hamiltonian**:

$$\hat{H} = t \sum_{\langle i, j \rangle} \left( \hat{a}_i^\dagger \hat{a}_j + \hat{b}_i^\dagger \hat{b}_j + \mathrm{h.c.} \right) + U_1 \sum_i \left(\hat{n}_{a,i} - \hat{n}_{b,i}\right)^2 + U_2 \sum_i \left(\hat{n}_{a,i} + \hat{n}_{b,i}\right)^2,$$

with frustrated hopping $t > 0$, repulsive relative-density interaction $U_1 \ge 0$, and attractive total-density interaction $U_2 \le 0$.

Historical notes, legacy branches, and early HPC directory trees used the **swapped** convention `RU1` ($U_1^{\mathrm{old}} \le 0$ for $(\hat{n}_a + \hat{n}_b)^2$) and `RU2` ($U_2^{\mathrm{old}} \ge 0$ for $(\hat{n}_a - \hat{n}_b)^2$). Every historical file indexed here explicitly records which convention it used.

## Files in This Directory

- `atlas.html`: **Interactive Numerical Physics Atlas** — a 100% standalone, offline-capable HTML dashboard (open directly in any browser via `file://`) covering all 32 curated datasets in `reproducibility/data/` (triangular and kagome phase diagrams across all observables, 2D real-space & 1st-BZ momentum-space correlation maps, interactive droplet scaling workbench with live OLS exponent fitting, collapsible finite-size/parameter scans, and BPQMC vs. QuSpin ED benchmarks). Regenerate after any dataset or `research/PROJECT_STATE.md` update with:
  ```bash
  python3 scripts/build-data-atlas.py
  ```
- `INDEX.md`: Complete catalog of every local PDF, PPTX, DOCX, mean-field script folder, and Jupyter notebook (including historical local notebooks and remote analysis notebooks), with legacy-vs-canonical `U1`/`U2` annotations.
- `theory-rank1-rank2.md`: Complete, step-by-step derivation of HS decoupling, rank-1 trial states, configuration weight, Green's function, fast $\mathcal{O}(N_{\mathrm{site}}^2 N_\tau)$ vector propagation, $n$-body estimators, numerical stabilization, rank-2 product states, and general $\Theta^2 = +I$ vs $\Theta^2 = -I$ TRS theorems.
- `physics-triangular-kagome.md`: Synthesized ground-state phase diagrams, observables, analytical and numerical droplet scaling $\xi \sim N^\alpha U_1^{-\beta}$ (with exact fit values and uncertainties), kagome pair-superfluid / hexagonal-collapse / single-site-collapse physics, and open questions.
