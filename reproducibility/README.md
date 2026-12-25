# Benchmark, Phase-Diagram & Live-Solver Reproduction

This directory provides a self-contained reproduction bridge connecting the
manuscript figures (`Fig. 1`, `Fig. 2`, and `Fig. S1`--`Fig. S13`) to the
curated datasets in `reproducibility/data/` and the open-source `BPQMC`
Fortran/MPI solver:

1. **Instant figure and schema reproduction** (`plot_figures.py`,
   `ed_checks.py`): regenerates every main-text master figure and inline
   Supplemental Material figure directly from `reproducibility/data/`:
   - **Main Fig. 1 (`figures/triangular_phase.pdf`):** triangular $U_1$--$n$ and
     $U_1$--$|U_2|/U_1$ phase diagrams, 2D droplet correlation
     $C_{\mathrm{SF}}(\boldsymbol{r})$, radial decay $C_{\mathrm{SF}}(r)$,
     multi-$L$ $R_{\mathrm{SF}}(\boldsymbol{K})$ scaling, and strong-coupling
     $\xi (U_1/t)^{1/6} \propto N_{\mathrm{tot}}^{1/6}$ collapse.
   - **Main Fig. 2 (`figures/kagome_phase.pdf`):** kagome $U_1$--$n$ and
     $U_1$--$|U_2|/U_1$ $\mathrm{IPR}$ phase diagrams, momentum- and real-space
     pair-superfluid order ($L=48$), finite-size $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$
     scaling, and the compact flat-band eigenstate $|\psi_{\mathrm{hex}}\rangle$.
   - **SM Fig. S1 (`figures/sm_benchmark.pdf`):** spacious $2\times 2$ BPQMC vs.
     QuSpin ED validation on $3\times 3$ triangular and $2\times 2\times 3$
     kagome clusters (`Sec. I.D`).
   - **SM Figs. S2--S4 (`figures/sm_tri_uniform.pdf`, `sm_tri_droplet.pdf`,
     `sm_tri_u2.pdf`):** inline subsection-paced triangular dispersion, 2D BZ
     $\pm\boldsymbol{K}$ Bragg structure factor, $1/L$ superfluid extrapolation,
     2D droplet total-density correlation, $L=30$--$60$ size independence,
     $N_{\mathrm{tot}}^{2/3}$ compressibility collapse, and attractive-$U_2$
     single-site collapse (`Secs. III.A--III.C`).
   - **SM Figs. S5--S8 (`figures/sm_kag_bands.pdf`, `sm_kag_psf.pdf`,
     `sm_kag_hex.pdf`, `sm_kag_u2.pdf`):** inline subsection-paced kagome
     flat-band vs. inverted $ab$-pair dispersion, $1/L$ pair-superfluid
     extrapolation up to $L=48$, dilute $n=1/18$ scaling, 2D hexagonal collapse
     density correlation, $C_{\mathrm{NN}}=1/6$ plateau, and attractive-$U_2$
     collapse cuts (`Secs. IV.A--IV.B`).
   - **SM Figs. S9--S13 (`figures/sm_model_ring.pdf`, `sm_model_biqh.pdf`,
     `sm_model_bilayer.pdf`, `sm_model_bond.pdf`, `sm_model_pyrochlore.pdf`):**
     inline geometric schematics for representative sign-problem-free frustrated
     models unlocked by BPQMC (`Secs. V.A--V.E`).
2. **Exact parameter catalog and canonical inputs (`configs/`):**
   [`configs/parameter_catalog.json`](configs/parameter_catalog.json) maps every
   panel of all five figures to its archived datasets, physical parameters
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

Regenerate schema checks and all five publication/SM figures from archived data:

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
python3 reproducibility/run_paper_point.py --target fig1c_tri_uniform_sf --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target fig1d_tri_droplet --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target fig2c_kag_psf --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target figs1a_ed_tri --quick --bpqmc-root /path/to/BPQMC
python3 reproducibility/run_paper_point.py --target figs3b_kag_hex_collapse --quick --bpqmc-root /path/to/BPQMC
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
archived datasets with `python3 reproduce.py --mode check`, regenerate all five
figures with `python3 reproduce.py --mode plot`, list the runnable targets via
`python3 reproducibility/run_paper_point.py --list`, and run `--quick` live
verifications for fig1c_tri_uniform_sf, fig1d_tri_droplet, fig2c_kag_psf,
figs1a_ed_tri, and figs3b_kag_hex_collapse. Summarize the measured observables
against the archived/ED references.
```

See [RESOURCES.md](RESOURCES.md) for compute expectations and
[VALIDATION.md](VALIDATION.md) for schema checks, estimator definitions, and
sampling-stiffness notes.
