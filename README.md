# Sign-problem-free Bosonic Projector Quantum Monte Carlo

**Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li**

[BPQMC software](https://github.com/YinkaiYu/BPQMC) ·
[Related BAFQMC preprint](https://arxiv.org/abs/2610.31541)

Zero-temperature simulations of frustrated interacting bosons face both the
quantum Monte Carlo (QMC) sign problem and strict thermal trace-convergence
chemical-potential bounds in grand-canonical bosonic auxiliary-field QMC.
This work develops sign-problem-free bosonic projector QMC (BPQMC) at fixed
particle number using rank-1 and rank-2 product trial wave functions, reducing
the per-slice scaling from $O(N^3)$ to $O(N^2)$ and establishing the general
time-reversal symmetry ($\Theta^2 = +I$) sign-free criterion. Using this
framework, we map the ground-state phase diagrams of two-flavor frustrated
Bose-Hubbard models on the triangular lattice (up to $60\times 60$ sites) and
the kagome lattice (up to $36\times 36\times 3$ sites), uncovering compressible
superfluid droplets on the triangular lattice and a pair-superfluid to
hexagonal-collapse transition on the kagome lattice.

## Read and explore

| Content | Location |
|---|---|
| Main manuscript | [main.tex](main.tex) |
| Supplemental Material, compiled with the manuscript | [SM.tex](SM.tex) |
| Bibliography | [references.bib](references.bib) |
| Publication figures | [figures/](figures/) |
| Repository documentation & notation map | [docs/](docs/README.md) |
| Interactive Markdown review mirrors | [review/](review/README.md) |
| Self-contained data, ED checks, and plotting | [reproducibility/](reproducibility/README.md) |
| Research notes and derivations | [note/](note/README.md) |
| Sanitized data inventory & literature audits | [research/](research/README.md) |

## Build the paper

Builds use Linux or WSL with TeX Live (`latexmk`, `pdflatex`, `bibtex`, REVTeX 4.2).
See [the manuscript guide](docs/manuscript.md) for dependencies and review diffs.

From the repository root on Linux/WSL:

```bash
bash scripts/build-manuscript.sh
```

From native Windows PowerShell with WSL installed:

```powershell
.\scripts\build-manuscript.ps1
```

The compiled PDF is written to `pdf/main.pdf` and includes both the main text
and Supplemental Material.

## Reproduce figures and ED checks

With Python 3.11 or newer:

```bash
python3 -m pip install -r reproducibility/requirements.txt
python3 reproduce.py --mode plot
```

See [reproducibility/README.md](reproducibility/README.md) for exact-diagonalization
benchmarks (`--mode ed`), optional live-solver verification (`--bpqmc-root`),
and canonical `U1`/`U2` dataset conventions.

## License

The reproduction scripts (`reproduce.py`, `reproducibility/`, `scripts/`) are
released under the [MIT license](LICENSE). This software license does not
relicense the manuscript text, bibliography, or publication figures.
