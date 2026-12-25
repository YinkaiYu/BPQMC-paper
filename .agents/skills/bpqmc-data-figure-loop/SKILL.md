---
name: bpqmc-data-figure-loop
description: >-
  Coordinate iterative HPC data campaigns, BPQMC solver fixes, provenance-tracked
  dataset updates in reproducibility/data/, and publication figure regeneration
  across concurrent agent sessions.
metadata:
  compatibility: antigravity codex opencode
---

# BPQMC Data, Solver & Figure Iteration Loop

Load this skill whenever you need to check or harvest HPC simulation batches,
record a new data request during manuscript editing, patch `.npz`/`.csv`
datasets in `reproducibility/data/`, or add/update figures in `figures/` without
colliding with concurrent sessions.

## 1. Session Check-In & Lane Isolation

1. Run `python3 scripts/project-status.py` and read
   `research/AUTHOR_PHILOSOPHY.md` and `research/PROJECT_STATE.md`
   before editing data or figures.
2. Respect concurrent ownership lanes:
   - **Data / HPC Lane:** `reproducibility/data/`, `reproducibility/patch_phase_data.py`, `research/PROJECT_STATE.md`, `research/hpc-inventory.md`, and gitignored `research/local/hpc-operations.md` (plus the sibling `BPQMC` solver repo when authorized).
   - **Manuscript / Prose Lane:** `main.tex`, `SM.tex`, `references.bib`, `review/*.md`.
   - **Shared Bridge (`reproducibility/plot_figures.py`, `figures/*.pdf`):** Check `git status --short` first; apply minimal targeted edits and commit/sync cleanly once verified.
3. Proactively plan multi-wave production campaigns (`REQ-*` in
   `research/PROJECT_STATE.md`, including larger-$L$ 2D phase diagrams,
   critical-window $1/L \to 0$ finite-size scaling, multi-`iniHam` hysteresis
   checks, and `auto_shift` / `pair_move_prob` runs) so idle or holiday cluster
   capacity stays productively stocked.

## 2. Launching & Harvesting HPC Runs Safely

Consult gitignored `research/local/hpc-operations.md` for SSH connection,
partition layout, and active campaign paths. Always enforce:

- **Strict Slurm non-interference:** Every submitted job MUST start with
  `#SBATCH -J yyk_...`. Never cancel, modify, or touch any job without the
  `yyk_` prefix.
- **Backfill & RNG invariants:** Always set an explicit finite walltime
  (`#SBATCH -t HH:MM:SS`) so `sched/backfill` packs single-core jobs onto
  partially allocated nodes; use positive **odd** Lehmer seeds (`seed % 2 == 1`);
  scale `shiftLoc` down at large $N_b$ to keep acceptance in `0.30..0.90`; and
  keep `Nwarm` modest (`10..50`) on large lattices ($L \ge 36$) so bins stream
  continuously to disk (discarding the initial 25% thermalization bins in
  post-processing).
- **Solver fixes during research:** If high-$N_b$, small-$U$, or large-$L$ runs
  expose a bug in `BPQMC`, fix it with a regression test in `BPQMC/tests/`,
  push to `BPQMC`, move the active remote binary (`mv bpqmc.out bpqmc.out.prev`)
  before recompiling so running jobs keep their open inode, and record the new
  solver commit in `research/PROJECT_STATE.md`.
- **Transfer hygiene:** Pull only compact processed summaries (`.json`, `.npz`,
  `.csv`) to `BPQMC-paper`—never multi-GB raw Markov chains.

## 3. Atomic Dataset Patching & Figure Verification

1. Update curated arrays and companion CSVs reproducibly via
   `reproducibility/patch_phase_data.py` (never ad-hoc unlogged binary edits),
   recording provenance in `reproducibility/data/manifest.json`.
2. Validate data schemas and regenerate figures:
   ```bash
   python3 reproduce.py --mode check
   python3 reproduce.py --mode plot
   ```
3. **Mandatory visual QA:** Render modified `figures/*.pdf` pages to 240-DPI
   PNGs in a temporary directory and inspect every panel visually (100%
   sans-serif DejaVu Sans, zero subplot titles, `(a)`–`(e)` flush with top
   spine, unified phase-diagram colorbars, zero text/curve/inset collisions,
   zero glaring white holes or jagged contour lines).
4. Update `research/PROJECT_STATE.md` (`REQ-*` status and Figure Matrix). When
   manuscript prose or captions also change, run sequential TeX builds
   (`scripts/build-manuscript.sh`, `scripts/count-prl-words.py --check`,
   `python3 scripts/sync-review.py --check-zh`, and
   `python3 scripts/test-manuscript-integrity.py`).
