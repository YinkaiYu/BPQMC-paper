# Validation Notes

## Scope of Self-Contained Checks

1. **Schema & notation check (`--mode check`):** verifies that processed CSV/JSON
   files in `reproducibility/data/` (when present) use canonical `U1 >= 0` and
   `U2 <= 0` headers, valid error bars, and consistent metadata.
2. **Exact diagonalization (`--mode ed`):** computes canonical ground-state
   energies, site densities, superfluid structure factors, pair-superfluid
   correlators, and inverse participation ratios on small triangular and kagome
   clusters using QuSpin in the fixed-$(N_a, N_b)$ sector.
3. **Optional live BPQMC comparison (`--bpqmc-root <path>`):** compares live
   BPQMC outputs against QuSpin ED on small clusters within $3\sigma$
   statistical tolerance.
