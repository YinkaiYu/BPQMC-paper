# Validation Notes

## Scope of Self-Contained Checks

1. **Schema & notation check (`python3 reproduce.py --mode check`):** verifies
   that `reproducibility/data/manifest.json` resolves every archived dataset and
   that processed CSV, JSON, and NPZ files under `reproducibility/data/` use
   canonical `U1 >= 0` and `U2 <= 0` headers/keys, zero legacy `RU1`/`RU2`
   headers, finite coordinate axes, and zero `Inf` values.
2. **Exact diagonalization (`python3 reproduce.py --mode ed`):** computes
   canonical ground-state energies, site densities, and double occupancies on
   small triangular clusters using QuSpin in the fixed-$(N_a, N_b)$ sector and
   verifies consistency against `reproducibility/data/benchmarks/observables.csv`.
3. **Optional live `BPQMC` comparison (`--bpqmc-root <path>`):** compares live
   `BPQMC` outputs against QuSpin ED on small clusters within $3\sigma$
   statistical tolerance.
4. **Live figure-point runner (`reproducibility/run_paper_point.py`):** stages
   canonical `bpqmc_v1` namelists from `reproducibility/configs/` into isolated
   directories, executes `bpqmc.out` with single-thread BLAS/MKL hygiene,
   computes `IPR_bar`, `IPR_sq`, `C_NN`, `R_SF(K)`, and `R_PSF(Gamma)` directly
   from raw equal-time outputs (`IPR`, `squareOcc`, `nearestOcc`,
   `SF_structure`, `PF_structure`), and prints side-by-side comparisons against
   archived/ED references stored in `configs/parameter_catalog.json`.
5. **Publication and SM figure suite (`python3 reproduce.py --mode plot`):**
   regenerates all **15** manuscript figures (2 main-text master figures and
   13 subsection-inline Supplemental Material figures) directly from
   `reproducibility/data/` and analytical definitions:
   - Main text: `figures/triangular_phase.pdf` (Fig. 1),
     `figures/kagome_phase.pdf` (Fig. 2).
   - Supplemental Material benchmarks & numerical diagnostics:
     `figures/sm_benchmark.pdf` (Fig. S1),
     `figures/sm_tri_uniform.pdf` (Fig. S2),
     `figures/sm_tri_droplet.pdf` (Fig. S3),
     `figures/sm_tri_u2.pdf` (Fig. S4),
     `figures/sm_kag_bands.pdf` (Fig. S5),
     `figures/sm_kag_psf.pdf` (Fig. S6),
     `figures/sm_kag_hex.pdf` (Fig. S7),
     `figures/sm_kag_u2.pdf` (Fig. S8).
   - Supplemental Material analytical model schematics (`SM Sec. V`):
     `figures/sm_model_ring.pdf` (Fig. S9),
     `figures/sm_model_biqh.pdf` (Fig. S10),
     `figures/sm_model_bilayer.pdf` (Fig. S11),
     `figures/sm_model_bond.pdf` (Fig. S12),
     `figures/sm_model_pyrochlore.pdf` (Fig. S13).

## Estimator Notes & Converged Domain Curation (`FB-27`)

- **$\mathrm{IPR}$ vs. $\overline{\mathrm{IPR}}$:** Archived phase-diagram
  `.npz` `IPR_data` arrays store the `squareOcc`-derived observable
  $\mathrm{IPR} = N_b^{-2} \sum_i \langle \hat n_{a,i}^2 \rangle = \frac{L_q}{2 N_b^2}\,\mathrm{squareOcc}$,
  which includes the onsite bosonic shot-noise term $\langle \hat n_{a,i} \rangle$
  (for example, $\mathrm{IPR} \approx 0.0285$ at $N_b = 36, L = 36$ in
  `triangular/tri_L36_phase_diagram.npz`). By contrast, the refactored `BPQMC`
  Fortran module (`obser_equal.f90`) outputs the shot-noise-free estimator
  $\overline{\mathrm{IPR}} = N_b^{-2} \sum_i \operatorname{Re}\overline{\langle \hat n_{a,i}\rangle_\phi^2}$,
  yielding $\overline{\mathrm{IPR}}^{-1/2} \approx L$ across the uniform phase
  at all fillings. `run_paper_point.py` reports both (`IPR_bar` and `IPR_sq`)
  so live outputs can be compared directly with either convention.
- **Normalized nearest-neighbor correlation $C_{\mathrm{NN}}$:**
  $C_{\mathrm{NN}} = \frac{L_q}{2 N_b^2}\,\mathrm{nearestOcc}$ matches
  `C_NN_data` in archived kagome datasets, plateauing at the exact flat-band
  compact localized state value $1/6 \approx 0.1667$ in Hexagonal Collapse and
  vanishing toward $0$ in Single-Site Collapse.
- **Correlation-length ratios $R_{\mathrm{SF}}(\boldsymbol{K})$ and
  $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$:** computed as
  $1 - \operatorname{Re} S(\boldsymbol{q} + \delta\boldsymbol{k}) / \operatorname{Re} S(\boldsymbol{q})$
  averaged over the minimal reciprocal-lattice neighbors $\delta\boldsymbol{k}$
  around $\boldsymbol{q}$, with leave-one-out jackknife standard errors over
  post-warmup measurement bins.
- **Ultra-high-density initialization hysteresis & strict domain curation:**
  Controlled `iniHam=0, 1, 2` comparison tests on the kagome lattice establish
  that at ultra-high boson numbers ($n \gtrsim 10^3$), uniform-trial cold starts
  (`iniHam=0`) experience acceptance freeze and local-minimum hysteresis,
  whereas hexagonal trial initialization (`iniHam=1, 2`) converges to the
  lower-energy Hexagonal Collapse state ($\mathrm{IPR} = 1/6$; for example,
  `squareOcc = 4.3200e12` at $n = 2\times 10^5, U_1 = 1$). Consequently,
  `figures/kagome_phase.pdf` (Fig. 2(a)) is strictly curated to the converged
  macroscopic window $n \in [2/9, 100]$, $U_1 \le 100$ (with the $n > 100$
  raw entries in `kagome/kag_L12_phase_diagram.npz` and the cold-start
  high-$n$ archives `kag_varyL_U1_0.1_n2e4.npz` / `kag_varyL_U1_1_n2e3.npz`
  excluded from publication plots), `figures/sm_kag_hex.pdf` (Fig. S7(b))
  plots $U_1 = 1, 10, 100$ within the converged window, and
  `figures/triangular_phase.pdf` (Fig. 1(a)) is strictly curated to
  $n \le 32$ where $\xi \ll L$. Ultra-small kagome clusters ($L = 6$, whose
  torus size is comparable to a single hexagon) are likewise excluded from
  Fig. 2(e) and Fig. S6(b).
- **Adaptive step sizes (`auto_shift`) & correlated pair moves (`pair_move_prob`):**
  Production `.nml` templates for large-$N_b$ and strong-coupling points enable
  `auto_shift = .true.` (adapting per-channel step sizes strictly during warmup
  and freezing them before production bins) and `pair_move_prob > 0` where
  helpful to prevent metastable trapping. The small-cluster ED benchmark
  templates keep `auto_shift = .false.` and `pair_move_prob = 0.0`.
- **Historical metadata honesty:** Where an archived `.npz` header omits the
  exact historical `dtau` (for example `kag_corr_snapshots.npz`,
  `tri_n2_U1_U2_L36.npz`, or `tri_varyLU_n2_b1024.npz`),
  `configs/parameter_catalog.json` records `"dtau": null` in the panel metadata
  alongside an explicit note specifying the recommended production template step.
