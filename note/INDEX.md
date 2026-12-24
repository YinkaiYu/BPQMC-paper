# Complete Catalog of Local Notes, Slides, and Notebooks

This catalog inventories all primary research artifacts digested into `BPQMC-paper/note/` and `BPQMC-paper/reproducibility/data/`.

**Notation key used in the `Convention` column:**
- **Canonical:** $U_1 \ge 0$ couples to $(\hat{n}_a - \hat{n}_b)^2$, $U_2 \le 0$ couples to $(\hat{n}_a + \hat{n}_b)^2$.
- **Legacy (`RU1/RU2` swapped):** `U1_old` ($\le 0$) couples to $(\hat{n}_a + \hat{n}_b)^2$, `U2_old` ($\ge 0$) couples to $(\hat{n}_a - \hat{n}_b)^2$.
- **Note on solver provenance:** All valid production data on HPC (`20251129_triangularU2map`, `20251227_triU2U1`, `20251111_U2map`, `20251219_KagU2U1`) was produced by the **local-update** solver (`main` / `triangular`), whereas the HMC branch (`feature/hmc-sampling`) was only exploratory/half-tuned.

---

## 1. Core Formulation, Symmetry Proofs, and Summary Presentations

| Source Artifact | Format | Key Content | Convention | Digested Into |
|---|---|---|---|---|
| `BPQMC我的手写note.pdf` (9 pp.) | Handwritten PDF | Eqs. (1)–(7): rank-1 trial state, Gaussian closure BCH proof, overlap $[P^\dagger B(2\theta,0)P]^{N_b}$, Green's function $G_{ij}$, fast local update & $N_b \gg 1$ limit, $n$-body correlators, two-flavor constructions 1 & 2, vector norm stabilization. | Basis-independent (`P`, `B`) | `theory-rank1-rank2.md` |
| `TRS无符号问题.docx` (8 pp.) | DOCX | Antiunitary TRS sign-free analysis: $\Theta^2 = -I$ orthogonality obstruction ($\langle P|\Theta P\rangle = 0$) and bosonic permanent indefiniteness ($|a|^2 - |b|^2$); $\Theta^2 = +I$ proof for rank-1 (even $N_b$) and general cross-flavor rank-2 permanent expansion $\sum_k \binom{N_b}{k}^2 |M_{\uparrow\uparrow}|^{2(N_b-k)} |M_{\uparrow\downarrow}|^{2k} \ge 0$. | Basis-independent ($\Theta^2=\pm I$) | `theory-rank1-rank2.md` |
| `BAFQMC-poster.pdf` | Poster PDF | "One More Thing" section: BPQMC $\mathcal{O}(N^2 N_\tau)$ rank-2 product state, $60\times 60$ triangular droplet, $36\times 36\times 3$ kagome PSF & hexagonal collapse, charge-4e analogy. | Legacy (`U1 <= 0`, `U2 >= 0` in main poster; canonical `U1` in droplet plot) | `physics-triangular-kagome.md` |
| `note/BosonicPQMC.pdf` (9 pp.) | PDF | Typeset/scan copy matching `BPQMC我的手写note.pdf` Eqs. (1)–(7). | Basis-independent | `theory-rank1-rank2.md` |
| `note/summary_BPQMC.pptx` / `.pdf` (4 pp.) | PPTX / PDF | Consolidated summary: triangular & kagome $U_1^{\mathrm{old}}\text{--}n$ and $U_1^{\mathrm{old}}\text{--}U_2^{\mathrm{old}}$ phase diagrams, droplet scaling vs $N$ and $U_1$ ($\Delta\tau=0.001$ check), finite-size phase boundaries. *(Slide header printed `-t`, while code/data used `RT=+1.0`.)* | Legacy (`U2` for $(\hat{n}_a-\hat{n}_b)^2$) | `physics-triangular-kagome.md` |
| `note/talk_CPS_20261024.pptx` (7 slides) | PPTX | CPS 2026 talk slides: **canonical** $U_1 (\hat{n}_a - \hat{n}_b)^2$ notation, triangular SF vs compressible critical droplet ($\xi \sim N^{1/6} U_1^{-1/5}$), kagome PSF ($\Gamma$ peak, charge-4e SC) vs hexagonal collapse (Bergman-Wu-Balents localized eigenstate) vs $U_2 < 0$ single-site collapse. | **Canonical** (`U1 >= 0`, `U2 <= 0`) | `physics-triangular-kagome.md` |
| `note/benchmark.pdf` (8 pp.) | PDF | Kagome $L=2$ ED vs BPQMC benchmarks across `iniHam` modes (`-1,0,1,2,3`), $t=\pm 1$, $N_b=1..4$, scanning `U1` and `U2`. | Legacy (`U2 >= 0`, `U1 <= 0`) | `physics-triangular-kagome.md`, `reproducibility/data/benchmarks/` |

---

## 2. Chronological Topical PDFs and Slide Decks under `note/`

### 2.1 Grand-Canonical BAFQMC Discovery Phase (2025-01 to 2025-05)
- `note/1dBHM/result20250121.pptx`, `result20250126.pptx`, `result20250208.pptx`, `result20250210.pptx`, `result20250314.pptx`: 1D two-flavor Bose-Hubbard chain and 3-site BHM benchmarks vs ED; discovery of grand-canonical $\mu$-bound / weight-pole divergence at low $T$ (`Legacy`).
- `note/triangle/result20250210.pptx`, `result20250225.pptx`, `result20250228.pptx`, `result20250308.pptx`, `result20250314.pptx`, `note/有限温的一些结果.pptx`: Triangular & kagome grand-canonical $\mu\text{--}\beta$ accessible region tests; negative one-body RDM eigenvalues and heavy-tailed outlier statistics near poles (`Legacy`).
- `note/result20250405.pptx` / `.pdf`, `note/result20250510.pptx` / `.pdf`: Attempts to regularize grand-canonical poles via pair-hopping $\Delta$ and truncation; motivates moving to fixed-$N_b$ projector QMC (`Legacy`).
- `note/20260429_discussion-BAFQMC/20260429discussion_BAFQMC-pole.pptx` / `.pdf`: Pole-cloud visualization of eigenvalues of $I - B(\beta,0)$ in the complex plane, $d_{\mathrm{pole}}$, and rare-spike sampling sequences near the free-boson band edge (`Legacy`).

### 2.2 BPQMC Benchmarks, Vector Optimization, and Lattice Phase Diagrams (2025-08 to 2026-05)
- `note/result20250824.pptx`, `result20251008.pptx`/`.pdf`, `result20251010.pptx`/`.pdf`, `result20251013.pptx`, `result20251104.pptx`, `result20251107.pptx`: Early BPQMC vs ED benchmarks on 3-site, triangular, and kagome lattices (`Legacy`).
- `note/result20251112.pptx`, `result20251115.pptx`: First kagome BPQMC phase-diagram explorations; discovery of hexagonal collapse with alternating $(+,-,+,-,+,-)$ phases, strong small-$N_b$ collapse, and PSF region (`Legacy`).
- `note/result20251120.pptx`, `result20251124.pptx`/`.pdf`, `result20251127.pptx`/`.pdf`, `note/PSF随尺寸的变化.pdf`: Vector-only $\mathcal{O}(N^2 N_\tau)$ speedup benchmarked ($7\times$ at $L=6$, $115\times$ at $L=12$, $150\times$ at $L=18$, scaling up to $L=48$); kagome PSF finite-size scaling at $L=6,9,12,15$ and autocorrelation diagnostics (`Legacy`).
- `note/Kagome晶格更精细的相图.pdf` (`result20251212_Kag.pptx`): Refined $L=12$ kagome diagram, $C_{\mathrm{NN}}$ nearest-neighbor correlator, $L=6..36$ phase-boundary scaling at $n=2, 1/9, 1/18$, and critical $N_b \in (27, 36)$ crossover from stronger collapse to hexagonal collapse (`Legacy`).
- `note/Kagome晶格加U1项的影响.pdf` (`result20251224_Kag.pptx`): Turning on $U_2^{\mathrm{canon}} < 0$ (legacy $U_1^{\mathrm{old}} < 0$) shrinks both PSF and hexagonal collapse and produces single-site collapse ($\mathrm{IPR} \approx 1$) (`Legacy`).
- `note/result20251201.pptx`, `result20251202.pptx`, `note/三角晶格的初步相图.pdf` (`result20251205_tri.pptx`): Triangular symmetric Trotter & $2\theta$ convergence tests ($2\theta=1024$ needed at $U_1 \sim 0.01$); initial $L=36$ phase map and $n=8, 2, 1/18$ cuts (`Legacy`).
- `note/三角晶格相图的内部.pdf` (`result20251213_tri.pptx`): Discovery of the compressible superfluid droplet ($\xi$ independent of $L \in [30,60]$, $\overline{\mathrm{IPR}}$ vs $\mathrm{IPR}$ shot-noise correction at low $n$, local SF/DW order inside the droplet, and resolution that the uniform SF regime preserves K-point density-wave correlations once $r=0$ shot noise is subtracted, leaving two thermodynamic phases: SF and droplet) (`Legacy`).
- `note/三角晶格加U1项的影响.pdf` (`result20260104_tri.pptx`), `result20260114_tri.pptx`/`.pdf`: Effect of $U_2^{\mathrm{canon}} < 0$ on triangular phase boundary; $\Delta\tau = 0.001$ re-verification showing universal $\xi \sim N^{1/6}$ slope independent of $U_1$ once Trotter error is controlled, plus data collapse vs $U_1 N^{-5/6}$ (`Legacy`).
- `note/result20260318_tri.pptx`: High-density $L=21$ ($\beta=256, \Delta\tau=0.001$) and $L=60$ droplet thermalization audit; reveals local-update slow thermalization at $U_1 \ge 1000$ and return to uniform SF at very high $N/L^2$ (`Legacy`).
- `note/result20260511_U1droplet.pptx`: Effect of small $U_2^{\mathrm{canon}} = -0.001 U_1$ on $L=18$ droplets; attractive total-density coupling triggers single-site collapse ($\xi \to 1$) above a critical particle number $N_c(U_1, U_2)$ (`Legacy`).

---

## 3. Jupyter Notebooks and Mean-Field / ED Scripts

### 3.1 Root & Historical Workspace Notebooks
- `pytest_userbasis.ipynb`: QuSpin `user_basis` + `tensor_basis` exact diagonalization prototype for $3\times 2$ triangular BHM (`Legacy`).
- `20240915_varyUU/density_std.ipynb`: Early grand-canonical density blocking analysis across $\beta, U$ (`Legacy`).
- `20240928_quspin/{BHM,FHM,SSH,quspin_basics-tutorial}.ipynb`: Reference QuSpin tutorial notebooks.
- `20250113_1dBHM/data_benchmarkL3_varyUU/compare.ipynb`, `data_benchmarkL4U0mu-2.5/compare.ipynb`, and `1dBHM.mlx`: 1D BHM ED-vs-DQMC comparisons (`Legacy`).
- `20250217_triangle/benchmark_varybetaU2_mu-2.1/compare.ipynb`, `EDcode_triangle/{pytest,EDtriangle}.ipynb`: Grand-canonical $3\times 2$ triangular ED-vs-DQMC comparisons (`Legacy`).
- `20250402_Kag_paring_test/L6_UU01_delta1/{density_compare,density_distribution,density_std}.ipynb`: Kagome grand-canonical outlier/histogram diagnostics with pairing $\Delta$ (`Legacy`).
- `20251009_kagome_benchmark/EDcode_kagome/{ED_kagome,ED_triangular}.ipynb`: Canonical-ready ED notebooks for $2\times 2\times 3$ kagome and $2\times 2$ / $3\times 3$ triangular BPQMC checks (`Legacy` labels inside `get_Hamiltonian_static`).
- `20251103_meanfield/{SF.md,*.m,*.mlx,*.nb}`: Triangular & kagome mean-field / Bogoliubov-de Gennes variational minimization scripts (`Legacy` $U_1, U_2$ in `SF.md`).
- `20251111_U2map/**/*.ipynb`: Local copies of kagome phase-diagram (`varyN/phaseDiagram.ipynb`), real-space correlation (`map.ipynb`, `mapKagome.ipynb`), and finite-size scaling (`varyL_psi-based/U20_n2e4/*.ipynb`) notebooks (`Legacy`).
- `20251129_triangularU2map/code_EDtriangular/ED_triangular.ipynb`: $3\times 3$ triangular ED reference calculation (`Legacy`).

### 3.2 `code_BPQMC` Notebooks (including `feature/hmc-sampling`)
- `code_BPQMC/test/archive_misc/{map,mapKagome}.ipynb`: Legacy real-space correlation and structure-factor plotting prototypes (`Legacy`).
- `code_BPQMC` `feature/hmc-sampling` branch (`test/hmc_report_template.ipynb`, `test/archive_small_benchmark/{hmc_small_benchmark_report,small_hmc_stage_report}.ipynb`): **Exploratory / half-tuned HMC** diagnostic report templates and small-system HMC-vs-local consistency notebooks. Production physics datasets on HPC did **not** use this branch; they were generated by the local-update solver.

### 3.3 Key Remote Analysis Notebooks (Cataloged by Lattice Campaign)
- **`20251129_triangularU2map/`**: `diagram/L36/{phaseDiagram,droplet,map,varyL_corr,sample}.ipynb`, `diagram/L21droplet/droplet.ipynb`, `diagram/L21droplet-beta256/droplet.ipynb`, `diagram/L60droplet/droplet.ipynb`, `varyLN/*/compare.ipynb`, `varyLU/*/compare.ipynb`, `benchmark/*/compare.ipynb` (`Legacy`).
- **`20251227_triU2U1/`**: `diagram_L18beta32/U1overU2abs_0.001-droplet-stable/{droplet,phaseDiagram,map,varyL_corr,sample}.ipynb`, `diagram_L18beta32/U1overU2abs_{0,0.001,0.01,0.1-verystable}/phaseDiagram.ipynb`, `varyU2U1/{L18n2beta32-stable,L36n2}/compare.ipynb` (`Legacy`).
- **`20251111_U2map/`**: `diagram_psi-based_L12/{phaseDiagram,map,mapKagome,varyL_corr,sample}.ipynb`, `strongercollapse-U20/{compare,mapKagome,sample}.ipynb`, `varyLU/{n1over18,n1over9,n2,n2-fine}/compare.ipynb` (`Legacy`).
- **`20251219_KagU2U1/`**: `diagram_U1overU2-{0.001,0.01,0.1}/{phaseDiagram,map,mapKagome,varyL_corr,sample}.ipynb`, `varyU2U1/{compare,map,mapKagome,varyL_corr,sample}.ipynb` (`Legacy`).
