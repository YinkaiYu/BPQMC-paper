# Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

**Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li**

[BPQMC software](https://github.com/YinkaiYu/BPQMC) ·
[Related BAFQMC preprint](https://arxiv.org/abs/2610.31541)

Unbiased zero-temperature simulation of strongly interacting frustrated bosons
stands as a fundamental challenge in quantum many-body physics. This work
establishes a sign-problem-free bosonic projector quantum Monte Carlo (BPQMC)
framework at fixed particle number using product trial condensates that remain
closed under one-body imaginary-time evolution, reducing many-boson overlaps,
equal-time observables, and local updates to single-particle vector operations
at $O(N_{\tau} N^{2})$ sweep cost. We prove that time-reversal symmetry with
$\Theta^{2} = +I$ guarantees strictly non-negative configuration weights,
including general cross-flavor couplings governed by bosonic permanents.
Applying BPQMC to frustrated two-flavor Bose-Hubbard models on triangular
lattices (up to $60 \times 60$ sites) and kagome lattices (up to
$48 \times 48 \times 3$ sites) reveals compressible self-bound superfluid
droplets obeying universal $N_{\mathrm{tot}}^{1/6}$ size scaling on the
triangular lattice alongside flat-band hexagonal collapse competing with
charge-$4e$-like pair superfluidity on the kagome lattice.

This repository contains the PRL manuscript and Supplemental Material,
publication figures, research notes and data inventories, and self-contained
reproduction scripts and archived datasets. For using and extending the
Fortran/MPI solver, visit the dedicated
[BPQMC software repository](https://github.com/YinkaiYu/BPQMC).

## Read and explore

| Content | Location |
|---|---|
| Main manuscript | [main.tex](main.tex) |
| Supplemental Material (compiled with `main.tex`; includes inline Figs. S1--S13) | [SM.tex](SM.tex) |
| Bibliography | [references.bib](references.bib) |
| Publication and SM figures (`triangular_phase.pdf`, `kagome_phase.pdf`, and 13 subsection-inline SM figures `sm_*.pdf`) | [figures/](figures/) |
| Interactive offline HTML Numerical Physics Atlas (all 32 datasets) | [note/atlas.html](note/atlas.html) (`python3 scripts/build-data-atlas.py`) |
| Repository documentation & canonical notation map | [docs/](docs/README.md) |
| Interactive Markdown review mirrors | [review/](review/README.md) |
| Self-contained data, ED checks, and plotting scripts | [reproducibility/](reproducibility/README.md) |
| Computational resource & validation guides | [RESOURCES.md](reproducibility/RESOURCES.md) · [VALIDATION.md](reproducibility/VALIDATION.md) |
| Structured research notes and derivations | [note/](note/README.md) |
| Sanitized dataset inventory & title positioning | [research/](research/README.md) |
| Standalone Fortran/MPI simulation software | [YinkaiYu/BPQMC](https://github.com/YinkaiYu/BPQMC) |

## Build the paper

Builds use Linux or WSL with TeX Live (`latexmk`, `pdflatex`, `bibtex`, REVTeX 4.2).
See [the manuscript guide](docs/manuscript.md) for dependencies, sequential build
discipline, PRL word counts, and review synchronization.

From the repository root on Linux/WSL:

```bash
bash scripts/build-manuscript.sh
```

From native Windows PowerShell with WSL installed:

```powershell
.\scripts\build-manuscript.ps1
```

The compiled PDF is written to `pdf/main.pdf` and includes both the main text
and Supplemental Material. To check the APS PRL equivalent word count and
refresh the KaTeX review mirrors after compiling:

```bash
python3 scripts/count-prl-words.py
python3 scripts/sync-review.py
```

## Reproduce figures, data checks, and ED benchmarks

The repository ships curated processed phase-diagram datasets, scaling tables,
correlation snapshots, and exact-diagonalization (ED) reference data under
`reproducibility/data/`. All datasets and scripts follow canonical notation
($t > 0$, $U_1 \ge 0$ for $(\hat n_a - \hat n_b)^2$, $U_2 \le 0$ for
$(\hat n_a + \hat n_b)^2$). See [reproducibility/README.md](reproducibility/README.md)
for data provenance, figure mapping, and canonical-to-legacy cross-references.

### Redraw publication and SM figures

With Python 3.11 or newer:

```bash
python3 -m pip install -r reproducibility/requirements.txt
python3 reproduce.py --mode plot
```

This regenerates the balanced 6-panel main-text master figures (`figures/triangular_phase.pdf` as Fig. 1 and
`figures/kagome_phase.pdf` as Fig. 2)
and all 13 subsection-inline Supplemental Material figures (`figures/sm_benchmark.pdf` as Fig. S1 through
`figures/sm_model_pyrochlore.pdf` as Fig. S13)
from the archived datasets under `reproducibility/data/`. To run a live BPQMC simulation for any individual figure panel in one command, use `python3 reproducibility/run_paper_point.py --list` and `--target <panel_id> --bpqmc-root /path/to/BPQMC`.

### Validate data schemas and run ED cross-checks

Validate all archived CSV, JSON, and NPZ files against the canonical schema:

```bash
python3 reproduce.py --mode check
```

Run small-cluster QuSpin exact-diagonalization checks (requires `quspin`, see
`reproducibility/requirements-ed.txt`), optionally cross-checking against a local
[BPQMC](https://github.com/YinkaiYu/BPQMC) checkout:

```bash
python3 -m pip install -r reproducibility/requirements-ed.txt
python3 reproduce.py --mode ed
python3 reproduce.py --mode ed --bpqmc-root /path/to/BPQMC
```

Run `python3 reproduce.py --mode all` to execute `--mode check`, `--mode ed`,
and `--mode plot` sequentially. Consult [reproducibility/RESOURCES.md](reproducibility/RESOURCES.md)
and [reproducibility/VALIDATION.md](reproducibility/VALIDATION.md) for runtime
requirements, estimator definitions, and archived sampling-stiffness notes.

## Citation

If you use this manuscript, data archive, or reproduction package in your
research, please cite this work (see also [CITATION.cff](CITATION.cff)):

```bibtex
@misc{yu2026bpqmc,
  title  = {Sign-Problem-Free Bosonic Projector Quantum Monte Carlo},
  author = {Yin-Kai Yu and Zhong-Chao Wei and Zi-Xiang Li},
  year   = {2026},
  url    = {https://github.com/YinkaiYu/BPQMC-paper}
}
```

For the companion Fortran/MPI solver repository, please also cite
[YinkaiYu/BPQMC](https://github.com/YinkaiYu/BPQMC).

## Questions and contributions

Questions, corrections, and suggestions about the manuscript or its reproduction
materials are welcome through this repository's
[issues](https://github.com/YinkaiYu/BPQMC-paper/issues) and pull requests.
For solver development, new models, or new observables, visit
[YinkaiYu/BPQMC](https://github.com/YinkaiYu/BPQMC).

## License

The reproduction scripts and utilities (`reproduce.py`, `reproducibility/`,
`scripts/`) are released under the [MIT license](LICENSE). External
dependencies retain their own licenses. This software license does not
relicense the manuscript text, bibliography, or publication figures.
