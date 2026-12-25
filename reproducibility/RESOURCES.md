# Computational Resources

## Local Reproduction (Plotting & ED Checks)

- **Figure regeneration (`python3 reproduce.py --mode plot`):** requires Python
  3.11+, `numpy`, `scipy`, and `matplotlib`; regenerates all **15** figures
  (`Figs. 1–2` and `Figs. S1–S13`) in seconds on a laptop.
- **Exact-diagonalization checks (`python3 reproduce.py --mode ed`):** requires
  `quspin` on small fixed-$N_b$ clusters (e.g., $2\times 2$ / $3\times 2$
  triangular and $2\times 2\times 3$ kagome at $N_b = 2$–$4$); runs in under
  one minute on a single workstation core.

## Large-Scale Production Simulations

Full phase-diagram and finite-size sweeps (up to $60\times 60$ triangular
lattices with $N_{\mathrm{tot}} \sim 10^6$ bosons and $48\times 48\times 3$
kagome lattices with $6912$ sites) were executed on multi-node CPU clusters
using the BPQMC Fortran/MPI solver (`YinkaiYu/BPQMC`). Because rank-1/rank-2
BPQMC scales as $O(N_\tau N^2)$ per sweep rather than $O(N_\tau N^3)$,
individual parameter points run comfortably on 1–28 MPI ranks within typical
cluster wall-time limits, while full 2D $(U_1, n)$ and $(U_1, U_2)$ scans
aggregate hundreds of parameter points. Compact processed observables are
archived under `reproducibility/data/` rather than shipping multi-terabyte raw
Monte Carlo trajectories.
