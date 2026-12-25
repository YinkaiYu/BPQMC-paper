# Benchmark & Phase-Diagram Reproduction

This directory contains self-contained reproduction tools for the BPQMC
manuscript:

1. **Exact-diagonalization (ED) verification** (`ed_checks.py`): verifies
   ground-state energies, densities, and correlation functions for small
   triangular and kagome two-flavor Bose-Hubbard clusters against canonical
   fixed-$N_b$ sectors ($U_1 \ge 0$, $U_2 \le 0$, $t > 0$) and validates the
   archived datasets in `reproducibility/data/`.
2. **Publication and SM figure generation** (`plot_figures.py`): generates the
   main-text figures (`figures/triangular_phase.pdf` as Fig. 1,
   `figures/kagome_phase.pdf` as Fig. 2, and `figures/kagome_collapse.pdf`
   as Fig. 3) and the Supplemental Material figures (`figures/benchmark.pdf`
   as Fig. S1, `figures/sm_triangular.pdf` as Fig. S2, and
   `figures/sm_kagome.pdf` as Fig. S3) directly from the processed datasets
   archived in `reproducibility/data/`.
3. **Optional live-solver verification** (`--bpqmc-root`): when an external
   `BPQMC` build is supplied explicitly via `--bpqmc-root`, runs small-system
   cross-checks without hardcoding sibling directory paths.
4. **Provenance-tracked dataset updates** (`patch_phase_data.py` and
   `data/provenance_patches/*.json`): atomically applies converged HPC rerun
   or system-size extension batches to both `.npz` arrays and companion `.csv`
   tables while logging lineage in `data/manifest.json`.

## Canonical vs. Legacy Data Conventions

All documentation, scripts, and plotted axes use canonical notation:

- $t > 0$: frustrated nearest-neighbor hopping
- $U_1 \ge 0$: repulsive $(\hat n_{a,i} - \hat n_{b,i})^2$ channel
- $U_2 \le 0$: attractive $(\hat n_{a,i} + \hat n_{b,i})^2$ channel

Raw historical datasets produced by earlier solver revisions used `RU2` for
$U_1$ and `RU1` for $U_2$. Processed datasets in `reproducibility/data/` record
explicit canonical `U1` and `U2` columns/arrays alongside provenance metadata
in `reproducibility/data/manifest.json`; see
[../docs/notation.md](../docs/notation.md).

## Commands

```bash
python3 -m pip install -r reproducibility/requirements.txt
python3 reproduce.py --mode check
python3 reproduce.py --mode plot
```

For QuSpin exact-diagonalization checks (and optional live BPQMC comparison):

```bash
python3 -m pip install -r reproducibility/requirements-ed.txt
python3 reproduce.py --mode ed
python3 reproduce.py --mode ed --bpqmc-root /path/to/BPQMC
```

See [RESOURCES.md](RESOURCES.md) for runtime/memory expectations and
[VALIDATION.md](VALIDATION.md) for schema checks, estimator definitions, and
archived sampling-stiffness notes.
