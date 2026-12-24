# Benchmark & Phase-Diagram Reproduction

This directory contains self-contained reproduction tools for the BPQMC
manuscript:

1. **Exact-diagonalization (ED) verification** (`ed_checks.py`): verifies
   ground-state energies, densities, and correlation functions for small
   triangular and kagome two-flavor Bose-Hubbard clusters against canonical
   fixed-$N_b$ sectors ($U_1 \ge 0$, $U_2 \le 0$, $t > 0$).
2. **Publication figure generation** (`plot_figures.py`): generates the
   schematic (`figures/schematic.pdf`) and publication plots from processed
   datasets stored in `reproducibility/data/` (or clearly labeled preliminary
   placeholders before processed datasets are populated).
3. **Optional live-solver verification** (`--bpqmc-root`): when an external
   `BPQMC` build is supplied explicitly via `--bpqmc-root`, runs small-system
   cross-checks without hardcoding sibling directory paths.

## Canonical vs. Legacy Data Conventions

All documentation, scripts, and plotted axes use canonical notation:

- $t > 0$: frustrated nearest-neighbor hopping
- $U_1 \ge 0$: repulsive $(\hat n_{a,i} - \hat n_{b,i})^2$ channel
- $U_2 \le 0$: attractive $(\hat n_{a,i} + \hat n_{b,i})^2$ channel

Raw historical datasets produced by earlier solver revisions used `RU2` for
$U_1$ and `RU1` for $U_2$. Processed datasets in `reproducibility/data/` record
explicit canonical `U1` and `U2` columns alongside provenance metadata; see
[../docs/notation.md](../docs/notation.md).

## Commands

```bash
python3 -m pip install -r reproducibility/requirements.txt
python3 reproduce.py --mode plot
python3 reproduce.py --mode check
python3 reproduce.py --mode ed
```
