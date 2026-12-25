# BPQMC Living Project State & Cross-Session Dashboard

> **Read this first in every new conversation.** Keep this file concise (~100 lines) and current—replace superseded status entries rather than appending infinitely. Private cluster hostnames, usernames, paths, and Slurm job IDs belong strictly in gitignored `research/local/hpc-operations.md`.

## 1. Current Baseline Snapshot

- **Manuscript title:** *Sign-Problem-Free Bosonic Projector Quantum Monte Carlo* (`main.tex` + `SM.tex`)
- **Latest settled review baseline:** `review-r2` (updating toward `review-r3` as new HPC data harvests land)
- **PRL word-count budget:** ~3652 / 3750 equivalent words (`scripts/count-prl-words.py`); **5** main-text billboard equations (`Eqs. (1)–(5)`), **3** main-text figures (`Figs. 1–3`), **3** SM figures (`Figs. S1–S3`), **141** verified citations.
- **Canonical Hamiltonian:** $\hat H = t \sum_{\langle ij\rangle}(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}) + U_1 \sum_i (\hat n_{a,i}-\hat n_{b,i})^2 + U_2 \sum_i (\hat n_{a,i}+\hat n_{b,i})^2$ ($t=1 > 0$, $U_1 \ge 0$, $U_2 \le 0$; legacy `RU2 -> U1`, `RU1 -> U2`).
- **Companion solver state (`YinkaiYu/BPQMC`):** Production `local` vector Metropolis updater with real-symmetric `DGEMM` kinetic fast path (~2.5x speedup), capped stabilization warnings, single-`d` scientific-notation namelist formatting, and 64-bit `(dble(Nbos) ** 2)` `IPR` normalization avoiding 32-bit overflow at $N_b \ge 46341$.

## 2. Figure-to-Dataset-to-Claim Matrix

| Figure | File | Source Datasets (`reproducibility/data/`) | Physical Claim & Current Data Status |
|---|---|---|---|
| **Fig. 1** | `figures/triangular_phase.pdf` | `triangular/tri_L36_phase_diagram.npz`, `tri_n2_U1_U2_L36.npz`, `tri_corr_snapshots.npz`, `droplet_scaling.csv` | Triangular $U_1$--$n$ and $U_1$--$U_2$ $R_{\mathrm{SF}}(\boldsymbol{K})$ phase diagrams, 2D QMC droplet density heatmap, radial $C_{\mathrm{SF}}(r)$ decay, and compressible $\xi (U_1/t)^{1/6} \propto N_{\mathrm{tot}}^{1/6}$ collapse ($L=18\text{--}60$). *(`tri_n2_U1_U2_L36` outlier reruns currently running in Wave 1.)* |
| **Fig. 2** | `figures/kagome_phase.pdf` | `kagome/kag_L12_phase_diagram.npz`, `kag_n2_U1_U2_L12.npz`, `kag_corr_snapshots.npz`, `kag_varyLU_n2.npz`, `kag_varyL_U1_0.1_n2e4.npz`, `kag_varyL_U1_1_n2e3.npz` | Kagome $U_1$--$n$ and $U_1$--$U_2$ $\mathrm{IPR}$ phase diagrams (shared colorbar), $L=36$ 2D QMC PSF vs. single-particle correlations, and $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ scaling ($n=2, L\le 36$; high-$n$ inset $L\le 48$). *(All 3 isolated historical outlier pixels resolved by converged Wave-1 multi-replica reruns; $n=2$ $L=42,48$ queued in Wave 2A.)* |
| **Fig. 3** | `figures/kagome_collapse.pdf` | `kagome/kag_corr_snapshots.npz` | Flat-band hexagonal CLS $(+,-,+,-,+,-)$ destructive-interference mechanism ($\varepsilon_{\mathrm{flat}}=-2t$), 2D QMC hexagonal collapse correlation, and $L=48$ PSF vs. $L=12$ Hexagonal radial profiles. *(Settled.)* |
| **Fig. S1** | `figures/benchmark.pdf` | `benchmarks/observables.csv`, `ed_vs_bpqmc.json` | Fixed-sector QuSpin ED vs. BPQMC validation on $3\times 3$ triangular and $2\times 2\times 3$ kagome clusters across $U_1>0$ and $U_2<0$. *(Settled.)* |
| **Fig. S2** | `figures/sm_triangular.pdf` | `triangular/droplet_scaling.csv`, `tri_varyLU_n2_b512.npz` / `tri_varyLU_n2_b1024.npz` | Droplet $L$-independence ($L=30$ vs. $60$), $n_{\mathrm{eff}} \propto N_{\mathrm{tot}}^{2/3}$ compressibility, $n=2$ finite-size $R_{\mathrm{SF}}(\boldsymbol{K})$ crossover ($L=12\text{--}48$, 22 fine $U_1$ points), and $U_2<0$ single-site collapse. *(Wave 2B extending $n=2$ to $L=54,60$.)* |
| **Fig. S3** | `figures/sm_kagome.pdf` | `kagome/kag_varyLU_n1over18.npz`, `kag_L12_phase_diagram.npz`, `kag_L12_U2ratio_*.npz`, `kag_n2_U1_U2_L12.npz` | Dilute $n=1/18$ $L$-scaling, finite-$N_b$ $C_{\mathrm{NN}} \to 1/6$ CLS plateau, $U_2<0$ PSF shift, and complete $U_1=0.1$ Hexagonal-to-Single-Site cut (including converged $|U_2|/U_1=1.0$). *(Settled.)* |

## 3. Active Data & Campaign Ledger (Manuscript <-> HPC Bridge)

When a manuscript review session identifies missing or noisy data, record a `REQ-*` row below (and mirror cluster job details in `research/local/hpc-operations.md`). When a data/HPC session harvests runs, patch `reproducibility/data/` via `reproducibility/patch_phase_data.py` and update the row status.

| ID | Target | Description | Status |
|---|---|---|---|
| `REQ-W1-KAG` | `Fig. 2(a),(b)`, `Fig. S3(d)` | Clean 4-replica warmed reruns of $(|U_2|/U_1=1, U_1=0.1)$, $(|U_2|/U_1=1, U_1=0.01)$, and $(n=10^4, U_1=0.5, U_2=0)$ with scaled `shiftLoc`. | **HARVESTED** (`IPR = 0.9810(1), 0.9620(7), 0.0138(10)`) |
| `REQ-TRI-FINE48` | `Fig. S2(c)` | Extract 22-point $R_{\mathrm{SF}}(\boldsymbol{K})$ up to $L=48$ ($2\theta=512, \Delta\tau=0.05$) into `tri_varyLU_n2_b512.npz`. | **HARVESTED** ($L=12\text{--}48$, 22 $U_1$ points) |
| `REQ-W1-TRI` | `Fig. 1(b)` | Clean 4-replica warmed reruns of 3 early-timeout pixels in `tri_n2_U1_U2_L36.npz`: $(|U_2|/U_1, U_1) = (0.5, 5), (10^{-3}, 10), (10^{-3}, 0.05)$. | **RUNNING** (4 replicas each active on cluster) |
| `REQ-W2A-KAG48` | `Fig. 2(e)` | Extend kagome $n=2, U_2=0$ $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ boundary scan from $L\le 36$ to $L=42, 48$ (10 $U_1$ points $\times$ 4 replicas). | **QUEUED / BACKFILLING** (streaming `Nwarm=10`) |
| `REQ-W2B-TRI60` | `Fig. S2(c)` / `main.tex` | Extend triangular $n=2, U_2=0$ $R_{\mathrm{SF}}(\boldsymbol{K})$ crossover scan from $L\le 48$ to $L=54, 60$ (11 $U_1$ points $\times$ 4 replicas). | **QUEUED / BACKFILLING** (streaming `Nwarm=10`) |

## 4. Settled Physics vs. Open Questions

- **Settled:** (1) Rank-1 closure $O(N_\tau N^2)$ vector propagation and $O(1)$ local ratio updates; (2) $\Theta^2=+I$ permanent positivity theorem vs. $\Theta^2=-I$ fermionic Kramers determinants and grand-canonical BAFQMC traces (constructive complementary framing); (3) Triangular Bogoliubov zero-point confinement $\xi \propto (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$, $n_{\mathrm{eff}} \propto N_{\mathrm{tot}}^{2/3}$; (4) Kagome flat-band charge-$4e$-like uniform PSF vs. six-site CLS Hexagonal Collapse ($\mathrm{IPR} \approx C_{\mathrm{NN}} \approx 1/6$) and $U_2<0$ Single-Site Collapse.
- **Open (under numerical study in Wave 2A/2B):** Asymptotic $L \to \infty$ behavior of the finite-size crossover/transition scale $U_{1,c}(L)$ at fixed filling $n=2$ on triangular ($L \le 60$) and kagome ($L \le 48$) lattices; global/hybrid sampling for the strong-coupling $n \ge 10^3, U_1 \ge 10$ stiffness corner.
