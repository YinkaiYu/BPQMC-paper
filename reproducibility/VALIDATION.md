# Validation Notes

## Scope of Self-Contained Checks

1. **Schema & notation check (`--mode check`):** verifies that
   `reproducibility/data/manifest.json` resolves every archived dataset and
   that processed CSV, JSON, and NPZ files under `reproducibility/data/` use
   canonical `U1 >= 0` and `U2 <= 0` headers/keys, zero legacy `RU1`/`RU2`
   headers, finite coordinate axes, and zero `Inf` values.
2. **Exact diagonalization (`--mode ed`):** computes canonical ground-state
   energies, site densities, and double occupancies on small triangular
   clusters using QuSpin in the fixed-$(N_a, N_b)$ sector and checks
   consistency against the ED reference values in
   `reproducibility/data/benchmarks/observables.csv`.
3. **Optional live BPQMC comparison (`--bpqmc-root <path>`):** compares live
   BPQMC outputs against QuSpin ED on small clusters within $3\sigma$
   statistical tolerance.
4. **Publication and SM figure suite (`--mode plot`):** regenerates
   `figures/triangular_phase.pdf` (Fig. 1), `figures/kagome_phase.pdf`
   (Fig. 2), `figures/kagome_collapse.pdf` (Fig. 3), `figures/benchmark.pdf`
   (Fig. S1), `figures/sm_triangular.pdf` (Fig. S2), and
   `figures/sm_kagome.pdf` (Fig. S3) directly from `reproducibility/data/`.

## Estimator Notes & Archived Sampling-Stiffness Provenance

- **$\mathrm{IPR}$ vs. $\overline{\mathrm{IPR}}$:** Archived phase-diagram
  `.npz` `IPR_data` arrays store the `squareOcc`-derived observable
  $\mathrm{IPR} = N_b^{-2} \sum_i \langle \hat n_{a,i}^2 \rangle$, which
  includes the onsite bosonic shot-noise term $\langle \hat n_{a,i} \rangle$
  (for example, $\mathrm{IPR} \approx 0.0285$ at $N_b=36, L=36$ in
  `triangular/tri_L36_phase_diagram.npz`). By contrast, the refactored `BPQMC`
  Fortran module (`obser_equal.f90`) outputs the shot-noise-free estimator
  $\overline{\mathrm{IPR}} = N_b^{-2} \sum_i \operatorname{Re}\overline{\langle \hat n_{a,i}\rangle_\phi^2}$,
  which cleanly yields $\overline{\mathrm{IPR}}^{-1/2} \approx L$ across the
  uniform phase at all fillings.
- **Kagome high-density strong-$U_1$ stiffness:** In
  `kagome/kag_L12_phase_diagram.npz` at $n \ge 10^3, U_1 \ge 10$, fixed-step
  local Metropolis updates suffer long autocorrelation times (marked as the
  hatched sampling-stiffness region in `figures/kagome_phase.pdf`), whereas
  genuine high-density PSF re-entrance at $U_1 \le 1$ is confirmed up to $L=48$
  in `kagome/kag_varyL_U1_0.1_n2e4.npz` and `kagome/kag_varyL_U1_1_n2e3.npz`.
