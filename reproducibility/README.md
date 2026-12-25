# Benchmark, Phase-Diagram & Live-Solver Reproduction

This directory provides a self-contained reproduction bridge connecting the
**15-figure** manuscript (`Figs. 1–2` and 13 subsection-inline Supplemental
Material figures `Figs. S1–S13`) to the curated datasets in
`reproducibility/data/` and the open-source `BPQMC` Fortran/MPI solver:

1. **Instant figure and schema reproduction** (`plot_figures.py`,
   `ed_checks.py`): regenerates every main-text and Supplemental Material figure
   directly from `reproducibility/data/` (and analytical definitions for
   band-dispersion and model schematics):
   - **Main Fig. 1 (`figures/triangular_phase.pdf`):** `(a)` $U_1$--$n$ phase
     diagram ($L=36, n \le 32$), `(b)` $U_1$--$|U_2|/U_1$ phase diagram
     ($L=36, n=2$), `(c)` 2D droplet correlation $C_{\mathrm{SF}}(\boldsymbol{r})$,
     `(d)` 1D radial $C_{\mathrm{SF}}(r)/C_{\mathrm{SF}}(0)$ contrast,
     `(e)` multi-$L$ $R_{\mathrm{SF}}(\boldsymbol{K})$ ($L=12$--$48$), and
     `(f)` strong-coupling $\xi (U_1/t)^{1/6} \propto N_{\mathrm{tot}}^{1/6}$
     collapse ($L=21, U_1 = 50$--$100$).
   - **Main Fig. 2 (`figures/kagome_phase.pdf`):** `(a)` $U_1$--$n$
     $\mathrm{IPR}$ phase diagram ($L=12, n \in [2/9, 100], U_1 \le 100$),
     `(b)` $U_1$--$|U_2|/U_1$ $\mathrm{IPR}$ phase diagram ($L=12, n=2$),
     `(c)` $\boldsymbol{M}\to\boldsymbol{\Gamma}\to\boldsymbol{K}\to\boldsymbol{M}$
     structure factors $S_{\mathrm{PSF}}(\boldsymbol{k})/n^2$ vs.
     $S_{\mathrm{SF}}(\boldsymbol{k})/n$ ($L=48$), `(d)` ring-averaged radial
     $C_{\mathrm{PSF}}(r)/n^2$ vs. $C_{\mathrm{SF}}(r)/n$ ($L=48$),
     `(e)` $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ scaling ($L=12$--$36$), and
     `(f)` hexagonal flat-band localized state $|\psi_{\mathrm{hex}}\rangle$.
   - **SM Fig. S1 (`figures/sm_benchmark.pdf`):** BPQMC vs. QuSpin ED on
     $3\times 3$ triangular and $2\times 2\times 3$ kagome clusters.
   - **SM Fig. S2 (`figures/sm_tri_uniform.pdf`):** triangular $\pm\boldsymbol{K}$
     dispersion, 2D hexagonal-BZ $S_{\mathrm{SF}}(\boldsymbol{k})$, and $1/L$
     $C_{\mathrm{SF}}(L/2)/n$ extrapolation.
   - **SM Fig. S3 (`figures/sm_tri_droplet.pdf`):** 2D droplet density
     correlation, $L=30$--$60$ size independence, and strong-coupling
     $n_{\mathrm{eff}}(U_1/t)^{-1/3} \propto N_{\mathrm{tot}}^{2/3}$ collapse.
   - **SM Fig. S4 (`figures/sm_tri_u2.pdf`):** attractive-$U_2$ droplet
     compression into single-site collapse ($L=18$).
   - **SM Fig. S5 (`figures/sm_kag_bands.pdf`):** kagome flat-band
     single-boson dispersion vs. inverted effective $ab$-pair dispersion.
   - **SM Fig. S6 (`figures/sm_kag_psf.pdf`):** $1/L$ PSF extrapolation
     ($L=12$--$48$) and dilute $n=1/18$ scaling ($L=12$--$36$).
   - **SM Fig. S7 (`figures/sm_kag_hex.pdf`):** 2D hexagonal collapse density
     correlation and $C_{\mathrm{NN}} = 1/6$ plateau ($U_1 = 1, 10, 100$).
   - **SM Fig. S8 (`figures/sm_kag_u2.pdf`):** attractive-$U_2$ PSF boundary
     shift and $U_1 = 0.1$ hexagonal-to-single-site cut.
   - **SM Figs. S9--S13 (`figures/sm_model_*.pdf`):** analytical model
     schematics for `SM Sec. V` (`sm_model_ring.pdf`, `sm_model_biqh.pdf`,
     `sm_model_bilayer.pdf`, `sm_model_bond.pdf`, `sm_model_pyrochlore.pdf`).
2. **Exact parameter catalog and canonical inputs (`configs/`):**
   [`configs/parameter_catalog.json`](configs/parameter_catalog.json) maps every
   panel of all 15 figures to its archived datasets, physical parameters
   (`lattice_type`, `L`, `Nbos`, `U1`, `U2`, `Beta = 2*theta`, `Ltrot`, `dtau`),
   and representative runnable targets. Thirteen ready-to-run `bpqmc_v1`
   namelist templates (`configs/*.nml`) keep simulation parameters versioned in
   the repository rather than cluttering manuscript prose.
3. **One-command live-solver runner (`run_paper_point.py`):** executes any
   cataloged figure point live through an external `BPQMC` build supplied via
   `--bpqmc-root /path/to/BPQMC` (or the `BPQMC_ROOT` environment variable),
   either at fast laptop scale (`--quick`) or full paper scale (`--production`),
   inside a fresh isolated directory.
4. **Provenance-tracked dataset updates** (`patch_phase_data.py` and
   `data/provenance_patches/*.json`): atomically applies converged rerun or
   system-size extension batches to `.npz` arrays and `.csv` tables while
   recording lineage in `data/manifest.json`.

## Canonical vs. Legacy Data Conventions

All documentation, scripts, configs, and plotted axes use canonical notation:

- $t > 0$: frustrated nearest-neighbor hopping (`t_hop = 1.0`)
- $U_1 \ge 0$: repulsive $(\hat n_{a,i} - \hat n_{b,i})^2$ channel
- $U_2 \le 0$: attractive $(\hat n_{a,i} + \hat n_{b,i})^2$ channel
- $\mathrm{Beta} = 2\theta$, $\Delta\tau = \mathrm{Beta} / L_{\mathrm{trot}}$,
  $N_{\mathrm{tot}} = 2 N_b$ (`rank2_product`)

Historical raw datasets produced by earlier solver revisions used `RU2` for
$U_1$ and `RU1` for $U_2$. Processed datasets in `reproducibility/data/` carry
canonical `U1` and `U2` headers/keys alongside lineage metadata in
`reproducibility/data/manifest.json`; see [../docs/notation.md](../docs/notation.md).

## One-Command Reproduction

Regenerate schema checks and all 15 publication/SM figures from archived data:

```bash
python3 -m pip install -r reproducibility/requirements.txt
python3 reproduce.py --mode check
python3 reproduce.py --mode plot
```

Run QuSpin exact-diagonalization checks (and optional live `BPQMC` verification):

```bash
python3 -m pip install -r reproducibility/requirements-ed.txt
python3 reproduce.py --mode ed
python3 reproduce.py --mode ed --bpqmc-root /path/to/BPQMC
```

List and run live `BPQMC` simulations for any figure panel (passing your local
`BPQMC` checkout via `--bpqmc-root` or `BPQMC_ROOT`):

```bash
python3 reproducibility/run_paper_point.py --list
python3 reproducibility/run_paper_point.py --target fig1c_tri_droplet --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target fig2c_kag_psf --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target figs1a_ed_tri --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target figs2b_tri_uniform_sf --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target figs7a_kag_hex_collapse --quick --bpqmc-root /path/to/BPQMC
```

Replace `--quick` with `--production` (and optionally `--np <ranks>` and
`--output runs/<name>`) to execute the exact archived paper parameters from
`reproducibility/configs/*.nml`. Pass `--dry-run` to inspect the staged
`bpqmc.nml` and `mpirun` command before launching, or `--json-out summary.json`
for machine-readable output.

## One-Prompt Agent Workflow

Hand both repositories (`BPQMC` and `BPQMC-paper`) to a coding agent with a
single prompt:

```text
Using my local BPQMC build at /path/to/BPQMC and BPQMC-paper, verify the
archived datasets with `python3 reproduce.py --mode check`, regenerate all 15
figures with `python3 reproduce.py --mode plot`, list the runnable targets via
`python3 reproducibility/run_paper_point.py --list`, and run `--quick` live
verifications for fig1c_tri_droplet, fig2c_kag_psf, figs1a_ed_tri,
figs2b_tri_uniform_sf, and figs7a_kag_hex_collapse. Summarize the measured
observables against the archived/ED references.
```

See [RESOURCES.md](RESOURCES.md) for compute expectations and
[VALIDATION.md](VALIDATION.md) for schema checks, estimator definitions, and
converged domain curation (`iniHam=0, 1, 2` hysteresis audit).
