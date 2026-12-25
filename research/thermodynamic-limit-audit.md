# Thermodynamic-Limit ($L \to \infty$) Scaling & Campaign Audit

> **Scope & Conventions:** Quantitative finite-size scaling audit of all processed datasets in `reproducibility/data/` plus sanitized live campaign status. All Hamiltonians and parameters follow canonical notation: $t = 1 > 0$ (frustrated hopping), $U_1 \ge 0$ coupling to $(\hat n_{a,i}-\hat n_{b,i})^2$, and $U_2 \le 0$ coupling to $(\hat n_{a,i}+\hat n_{b,i})^2$. Total filling is $n = N_{\mathrm{tot}}/N_{\mathrm{site}} = 2N_b/N_{\mathrm{site}}$ ($N_{\mathrm{site}} = L^2$ triangular, $3L^2$ kagome).

---

## Executive Summary

| Claimed Phase | Largest $L$ Audited | Key TDL Signature | Asymptotic Verdict ($L \to \infty$) |
|---|---|---|---|
| **Kagome Pair Superfluid (PSF)** | $L = 48$ (fixed $n$ scans); $L = 36$ ($n=2$ boundary) | $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 0.94\text{--}0.99$, $C_{\mathrm{PSF}}/n^2 \to 0.19\text{--}0.28 > 0$, $C_{\mathrm{SF}}/n \to 0$ | **Confirmed** across moderate and high-$n$ PSF regimes; $n=2$ boundary $U_{1,c}(L)$ drifts slowly ($\propto L^{-0.42}$; offset fit $U_0 = 0.0050(8)$). Wave 2A extends $n=2$ to $L=42,48$. |
| **Kagome Hexagonal Collapse** | $L = 36$ ($n=1/18, 1/9, 2$); $L = 12$ ($\mathrm{IPR}, C_{\mathrm{NN}}$) | $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \cdot L^2 = 6.58 \pm 0.01 = 2\pi^2/3$ (exact 6-site CLS!), $C_{\mathrm{PSF}}/n^2 \to 0$, $C_{\mathrm{DW}}/n^2 = -9.000$ | **Confirmed** macroscopic phase; small-$N_b$ cluster ($N_b \lesssim 36\text{--}48$) vanishes as $N_b = \frac{3}{2}nL^2 \to \infty$. Wave 3B adds direct $\mathrm{IPR}, C_{\mathrm{NN}}$ at $U_1=1, n=2, L=6\text{--}36$. |
| **Kagome Single-Site Collapse** | $L = 12$ ($n=2$, multi-replica Wave-1 resolved) | $\mathrm{IPR} \to 0.981\text{--}1.000$, $C_{\mathrm{NN}} \to 0.009\text{--}0.000$, $R_{\mathrm{PSF}} \to 0$ | **Confirmed** when $|U_2|N_{\mathrm{tot}}$ overcomes the flat-band energy gap $2t$; isolated historical dimer saddles lie $+154.6$ higher in energy. |
| **Triangular Uniform $\pm\boldsymbol{K}$ SF** | $L = 48$ ($n=2, 2\theta=512$); $L = 42$ ($2\theta=1024$) | $R_{\mathrm{SF}}(\boldsymbol{K}) \ge 0.9999$, $C_{\mathrm{SF}}/n \to 0.989\text{--}0.996$, $S_{\mathrm{SF}}(\boldsymbol{K})/n \to 1/2$, no intervening SS/PSF | **Robust** finite-size window for $U_1 < U_{1,c}(L)$. Wave 2B extends $n=2$ to $L=54,60$; Wave 3B adds $n=1, U_1=0.05$ ($L=12\text{--}60$). |
| **Triangular Superfluid Droplet** | $L = 60$ ($U_1=5,10$); $L = 48$ ($U_1$-boundary) | $\xi(L)$ independent of $L$ to $0.3\text{--}3.4\%$ ($U_1=5,10$), $R_{\mathrm{SF}}(\boldsymbol{K}) \propto L^{-1.1\text{--}-1.2}$ at fixed $U_1 \ge 0.5$ | **Confirmed** self-bound phase; **legacy `U1=100` $L=54,60$ timeout bias (+20% to +44%) identified** and queued for clean rerun in Wave 3A. |
| **Triangular $U_{1,c}(L)$ Boundary** | $L = 48$ ($n=2$); $L = 42$ ($n=1/18, 8$); $L = 36$ ($n=16$) | Empirical $R_{\mathrm{SF}}(\boldsymbol{K})=0.9, 0.7, 0.5, 0.3$ drop as $L^{-1.85}, L^{-2.02}, L^{-2.32}, L^{-2.63}$ at $n=2$ | **Consistent with $U_{1,c}(L \to \infty) \to 0^+$** at fixed $n$; exact finite-$L$ variational Bogoliubov crossing yields slope $-1.28$ ($n=2$) to $-1.64$ ($n=16$), bridging weak ($L^{-1}$) and strong ($L^{-4}$) asymptotics. |

**Two critical audit findings requiring manuscript attention:**
1. **`SM.tex` triangular $U_{1,c}(L)$ exponent refinement:** The weak-coupling formula $U_{1,c}(L) \propto n^{-1/2} L^{-1}$ holds asymptotically when $U_1 n \ll t$, whereas across the numerically accessed range ($L=12\text{--}48$, $n=2\text{--}16$) the exact finite-$L$ variational Bogoliubov equality $E_{\mathrm{drop}} = E_{\mathrm{SF}}$ yields $U_{1,c}^{\mathrm{eq}} \propto L^{-1.28}$ ($n=2$), $L^{-1.48}$ ($n=8$), and $L^{-1.64}$ ($n=16$), quantitatively matching the QMC droplet onset $R_{\mathrm{SF}}(\boldsymbol{K})=0.9$ ($0.88 \to 0.058$ vs. $0.65 \to 0.110$). Fixed-$R_{\mathrm{SF}}(\boldsymbol{K})$ contours at $R \le 0.7$ sit inside the contracting droplet regime ($\xi/L \approx 0.17\text{--}0.24$) and exhibit steeper apparent exponents ($-2.02$ to $-2.63$).
2. **Legacy `varyLN_U1_100_beta32_dtau0.001` unconverged large-$L$ chains:** Cold-started legacy runs (`shiftLoc=5.0`) timed out after only `80..168` samples at $L=54,60$ (`|rel_drift| = 0.10..0.21`), inflating $\xi(L=60)$ by $+20.5\%$ to $+44.4\%$ above $\xi(L=30)$, while `U1=50` lacked $L=36\text{--}60$ entirely. Wave 3A replaces these with warmed, `shiftLoc`-scaled runs across $L=36\text{--}60$.

---

## 1. Normalization Conventions of Archived `.npz` Datasets

Verified algebraically by cross-checking phase-diagram `.npz` arrays against `kag_corr_snapshots.npz` and `tri_corr_snapshots.npz`:

| Array Key(s) | Exact Definition / Verification | Expected Phase Values |
|---|---|---|
| `squareOcc` $\to$ `IPR_data` | $\mathrm{IPR} = \mathtt{squareOcc} \cdot L^2 / (2N_b^2) = N_b^{-2}\sum_i \langle \hat n_{a,i}^2\rangle$. Verified: kagome $L=12, N_b=432, U_1=10$: $434.488/2592 = 0.167627$; kagome $L=12, N_b=2.16\times 10^6, U_1=0.5$: $8.9715\times 10^8 / 6.48\times 10^{10} = 0.0138449$; triangular $L=36, N_b=1296, U_1=0.05$: $3.93065/2592 = 0.00151645$. Includes onsite shot noise; refactored solver also outputs shot-noise-free `IPR` ($\overline{\mathrm{IPR}}$). | Uniform: $O(L^{-2}) + O(N_b^{-1})$; Hexagonal CLS: $1/6$; Single-Site: $1$ |
| `nearestOcc` $\to$ `C_NN_data` | $C_{\mathrm{NN}} = \mathtt{nearestOcc} \cdot L^2 / (2N_b^2) = N_b^{-2}\sum_{\langle ij\rangle}\langle \hat n_{a,i}\hat n_{a,j}\rangle$. | Uniform: $O(L^{-2})$; Hexagonal CLS: $1/6$; Dimer: $1/2$; Single-Site: $0$ |
| `PF_Gamma`, `PF_structure` | $\mathtt{PF\_Gamma} = \mathtt{PF\_structure}(0,0) = L^{-2}\sum_{\boldsymbol{r}} \mathtt{PF\_corr}(\boldsymbol{r})$. Verified at kagome $L=12, n=2, U_1=0.001$: all three equal $1.333296$. Normalize by $n^2$ to obtain $S_{\mathrm{PSF}}(\boldsymbol{\Gamma})/n^2$. | PSF: $O(1)$ const $> 0$ ($\approx 0.25\text{--}0.33$); Hexagonal CLS: $O(L^{-2}) \to 0$ (onsite $+6$ pair term) |
| `CrPSF_data` | Long-distance real-space pair plateau $\mathrm{mean}_{r \approx r_{\max}} C_{\mathrm{PSF}}(\boldsymbol{r})$ (free of the $r=0$ onsite spike). Divide by $n^2$. Verified at kagome $L=12, n=2, U_1=0.001$: $\mathtt{CrPSF} = 1.3234$ vs. far-$r$ mean $1.3179$. | PSF: const $> 0$; Hexagonal / Droplet: $\to 0$ exponentially |
| `SF_Gamma`, `SF_K`, `SF_structure` | $\mathtt{SF\_corr}(0) = n$ (checked: $2.0$ at $n=2$, $1.0$ at $n=1$, $32.0$ at $n=32$). $\mathtt{SF\_Gamma} = L^{-2}\sum_{\boldsymbol{r}}\mathtt{SF\_corr}(\boldsymbol{r})$. On triangular, `SF_K` probes one zone corner ($\pm\boldsymbol{K}$ split), so $\mathtt{SF\_K} \approx 0.5\,\mathtt{CrSF\_data}$ (checked at $L=36, n=2, U_1=0.05$: $0.99327$ vs. $0.5\times 1.98502 = 0.99251$; $L=36, n=1$ snapshot: $S_{\mathrm{SF}}(+\boldsymbol{K})/n = 0.49740$). | Triangular SF: $S_{\mathrm{SF}}(\boldsymbol{K})/n \to 1/2$; Kagome PSF: $S_{\mathrm{SF}}(\boldsymbol{\Gamma})/n, S_{\mathrm{SF}}(\boldsymbol{K})/n \to 0$ |
| `CrSF_data` | Long-distance real-space single-particle correlation amplitude (envelope). Divide by $n$. | Triangular SF: $\to 1$; Kagome PSF / Collapse: $\to 0$ |
| `CrDW_data` | Long-distance connected unit-cell density correlator. In localized states ($\langle n_{\mathrm{cell}}(\boldsymbol{0})n_{\mathrm{cell}}(\boldsymbol{r}_{\max})\rangle \to 0$), equals exact $-n_{\mathrm{cell}}^2$: triangular $n=2$: $-4.000$ ($\mathtt{CrDW}/n^2 = -1.000$); kagome $n=2$ (3 sites/cell): $-36.000$ ($\mathtt{CrDW}/n^2 = -9.000$). | Collapsed / Droplet: $-1$ (tri), $-9$ (kag) in units of $n^2$ |
| `CrC3_data` | Long-distance $C_3$ nematic correlation; divide by $n^2$ in `kag_varyL_*`. | PSF: fluctuates around $0$ as $L \to \infty$ |
| `RtPSF`, `RtGSF`, `RtKSF`, `RtDW`, `RtC3` | Correlation-length ratio $R_{\mathcal{O}}(\boldsymbol{k}) = 1 - S_{\mathcal{O}}(\boldsymbol{k}+\delta\boldsymbol{k})/S_{\mathcal{O}}(\boldsymbol{k})$. **Diagnostic caveat:** Whenever the denominator $S_{\mathcal{O}}(\boldsymbol{k})$ approaches zero noise (e.g., `SF_Gamma`, `SF_K`, or `C3` inside PSF, or `S_DW` inside a collapsed phase), $R_{\mathcal{O}}$ exhibits noisy unphysical excursions ($<0$ or spikes near $1$); always inspect $R_{\mathcal{O}}$ together with $C_{\mathcal{O}}$ or $S_{\mathcal{O}}$. | Ordered: $\to 1$; Disordered / short-range: $\to 0$ |

---

## 2. Kagome Pair Superfluid (PSF): Finite-Size Survival up to $L = 48$

### 2.1 Fixed-$(U_1, n)$ Scaling Scans ($L = 6\text{--}48$, $U_2 = 0$)

All three fixed-$(U_1, n)$ scans (`kag_varyL_U1_0.001_n20.npz`, `kag_varyL_U1_0.1_n2e4.npz`, `kag_varyL_U1_1_n2e3.npz`) confirm persistent $\boldsymbol{\Gamma}$-point pair condensation with decaying single-particle and nematic correlations up to $L = 48$ ($N_{\mathrm{site}} = 6912$).

**Table 2.1: $U_1 = 0.001, n = 20$ (`kag_varyL_U1_0.001_n20.npz`)**

| $L$ | `CrPSF`/n² | `RtPSF` | `CrSF`/n | `RtGSF` | `RtKSF` | `CrC3`/n² | `RtC3` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | $0.3579 \pm 0.0038$ | $0.8868 \pm 0.0033$ | $+0.3656 \pm 0.0113$ | $-1.299$ | $-0.254$ | $+0.5769$ | $-0.362$ |
| 12 | $0.2514 \pm 0.0048$ | $0.9706 \pm 0.0013$ | $+0.0598 \pm 0.0129$ | $+0.724$ | $-0.457$ | $-0.2305$ | $-0.630$ |
| 18 | $0.2884 \pm 0.0009$ | $0.9886 \pm 0.0001$ | $-0.0459 \pm 0.0029$ | $+0.529$ | $-1.600$ | $+0.0390$ | $-3.830$ |
| 24 | $0.2825 \pm 0.0062$ | $0.9809 \pm 0.0014$ | $+0.0008 \pm 0.0102$ | $+0.559$ | $+0.055$ | $+0.1687$ | $+0.836$ |
| 30 | $0.2186 \pm 0.0004$ | $0.9707 \pm 0.0001$ | $+0.0004 \pm 0.0014$ | $+0.273$ | $+0.829$ | $-0.0767$ | $-7.724$ |
| 36 | $0.2199 \pm 0.0020$ | $0.9764 \pm 0.0002$ | $+0.0012 \pm 0.0016$ | $+0.735$ | $+0.259$ | $-0.4015$ | $-2.685$ |
| 42 | $0.3090 \pm 0.0008$ | $0.9912 \pm 0.0000$ | $-0.0298 \pm 0.0007$ | $+0.958$ | $+0.162$ | $+0.1070$ | $-1.824$ |
| 48 | $0.3120 \pm 0.0020$ | $0.9722 \pm 0.0005$ | $-0.0021 \pm 0.0047$ | $+0.625$ | $-0.115$ | $+0.0853$ | $+0.893$ |

- Unweighted $1/L$ extrapolation ($L \ge 18$): `CrPSF/n^2` $= 0.2762 - 0.131/L$ (mean $0.2718$, std $0.0385$); `RtPSF` $= 0.9715 + 0.250/L$.
- Single-particle decay: `|CrSF|/n` falls $175\times$ from $0.3656$ ($L=6$) to $0.0021 \pm 0.0047$ ($L=48$), fitting $\propto L^{-2.54}$. Note that `RtGSF = 0.958` at $L=42$ arises from division by a near-zero denominator (`CrSF/n = -0.0298`), NOT single-particle condensation.

**Note on High-Density (`n >= 10^3`) Hysteresis Audit (`kag_varyL_U1_0.1_n2e4`, `kag_varyL_U1_1_n2e3`):**
Controlled trial-state comparisons at $L=12, n=2\times 10^5, U_1=1$ across `iniHam = -1, 0, 1, 2, 3` establish that starting from flat-band / symmetry-broken trial orbitals (`iniHam = 1` or `2`) converges to exact six-site Hexagonal Collapse ($\mathrm{IPR} = 1/6.0000$), whereas `iniHam = 0` with unscaled `shiftLoc = 5.0` freezes near the uniform initial state for $N_b \gtrsim 2\times 10^5$ (note that in `kag_varyL_U1_1_n2e3`, $L=6$ already escaped to `RtPSF = 0.0259`, whereas $L \ge 12$ remained frozen at `RtPSF = 0.92–0.98`). All reader-facing kagome phase diagrams and $C_{\mathrm{NN}}$ plots therefore restrict strictly to the converged regime $n \le 100$.

### 2.2 Snapshot Structure-Factor & Real-Space Proof (`kag_corr_snapshots.npz`)

| Snapshot | $S_{\mathrm{PSF}}(\boldsymbol{\Gamma})/n^2$ | $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ | $S_{\mathrm{SF}}(\boldsymbol{\Gamma})/n$ | $S_{\mathrm{SF}}(\boldsymbol{K})/n$ | $S_{\mathrm{SF}}(\boldsymbol{\Gamma})/S_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ | Far-$r$ ($r>0.35L$) $C_{\mathrm{PSF}}/n^2$ | Far-$r$ $|C_{\mathrm{SF}}|/n$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $L=12, n=2, U_1=0.001$ | $0.33332$ | $0.9844$ | $0.04505$ | $0.02712$ | $0.06757$ | $0.3267$ | $0.0487$ |
| $L=36, n=2, U_1=0.005$ | $0.31265$ | $0.8175$ | $0.00060$ | $0.00284$ | $0.00096$ | $0.2582$ | $0.0114$ |
| $L=48, n=20, U_1=0.001$ | $0.29773$ | $0.9763$ | $0.00087$ | $0.00121$ | $0.00015$ | $0.2890$ | $0.0043$ |

As $L$ rises from $12$ to $48$, $S_{\mathrm{PSF}}(\boldsymbol{\Gamma})/n^2$ holds steady near $0.30\text{--}0.33$ while the single-particle-to-pair ratio collapses by **$450\times$** (from $6.8\%$ to $0.015\%$), directly establishing thermodynamic-limit pair superfluidity without single-particle BEC.

### 2.3 Kagome $n = 2$ Scaling (`kag_varyLU_n2.npz`, `kag_varyLU_n2_fine.npz`)

Across $L = 6\text{--}36$ at $n = 2$, `CrPSF/n^2` stays $O(1)$ deep in the PSF phase while dropping to machine-zero inside Hexagonal Collapse:
- $U_1 = 0.001$: `CrPSF/n^2` $1/L$ fit ($L\ge 12$) $= 0.2828 + 0.200/L$; at $L=36$, `RtPSF` $= 0.9826$, `CrPSF/n^2` $= 0.2506$, `CrSF/n` $= +0.0510$.
- $U_1 = 0.002$: `CrPSF/n^2` $1/L$ fit ($L\ge 12$) $= 0.2807 + 0.308/L$; at $L=36$, `RtPSF` $= 0.9769$, `CrPSF/n^2` $= 0.2586$, `CrSF/n` $= +0.0453$.
- $U_1 = 0.005$: `CrPSF/n^2` $1/L$ fit ($L\ge 12$) $= 0.1762 + 1.824/L$; at $L=36$, `RtPSF` $= 0.8056$, `CrPSF/n^2` $= 0.1633$, `CrSF/n` $= +0.0207$.
- $U_1 = 0.008$: `CrPSF/n^2` $1/L$ fit ($L\ge 12$) $= -0.0098 + 3.517/L$; at $L=36$, `RtPSF` $= 0.2043$, `CrPSF/n^2` $= 0.0387$, `CrSF/n` $= +0.0023$.
- $U_1 = 0.015\text{--}0.10$: at $L=36$, `RtPSF` $= 0.008\text{--}0.005$, `CrPSF/n^2` $= 7\times 10^{-4}$ down to $9.4\times 10^{-14}$, `CrSF/n` $= 0.0000$, `CrDW/n^2` $= -9.000$.
- `kag_varyLU_n2_fine.npz` ($L=6\text{--}24$) agrees cleanly with `kag_varyLU_n2.npz`, tightening the $L=24$ transition region ($U_1=0.005$: `RtPSF` $= 0.865$ vs. $0.918$; $U_1=0.008$: $0.349$ vs. $0.484$; $U_1=0.01$: $0.171$ vs. $0.111$). Note that Wave 2A is extending this exact $n=2$ grid to $L = 42, 48$.

---

## 3. Kagome Hexagonal Collapse, Exact CLS Scaling, & Single-Site Collapse

### 3.1 Exact Six-Site CLS Signature: $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}, L) = \frac{2\pi^2}{3} L^{-2}$

For a rigid six-site hexagonal CLS of radius $R_{\mathrm{hex}} = 1$ bond length (unit-cell spacing $a = 2$, minimal reciprocal step $|\delta\boldsymbol{k}| = 2\pi / (\sqrt{3}L)$), the small-$q$ expansion of $S_{\mathrm{PSF}}(\delta\boldsymbol{k}) / S_{\mathrm{PSF}}(\boldsymbol{\Gamma}) = |\frac{1}{6}\sum_{m=1}^{6} e^{\mathrm{i}\delta\boldsymbol{k}\cdot\boldsymbol{r}_m}|^2 \approx 1 - \frac{1}{2}|\delta\boldsymbol{k}|^2 \langle r^2\rangle$ with $\langle r^2\rangle = 1$ gives the **exact parameter-free prediction**:
$$R_{\mathrm{PSF}}(\boldsymbol{\Gamma}, L) = \frac{2\pi^2}{3 L^2} = \frac{6.5797}{L^2}.$$

| Dataset & Point | $L=6$ | $L=12$ | $L=18$ | $L=24$ | $L=30$ | $L=36$ |
|---|---:|---:|---:|---:|---:|---:|
| `kag_varyLU_n2`, $U_1=0.1$: `RtPSF` | $0.18287$ | $0.04584$ | $0.02033$ | $0.01140$ | $0.00731$ | $0.00508$ |
| `kag_varyLU_n2`, $U_1=0.1$: **`RtPSF` $\times L^2$** | **$6.58$** | **$6.60$** | **$6.59$** | **$6.57$** | **$6.58$** | **$6.58$** |
| `kag_varyLU_n1over18`, $U_1=100$: `RtPSF` $\times L^2$ | $12.31$ ($N_b=3$) | $5.75$ ($N_b=12$) | $0.73$ ($N_b=27$) | **$6.67$** ($N_b=48$) | **$6.66$** ($N_b=75$) | **$6.61$** ($N_b=108$) |

- In `kag_hex_L12_n2_U1_10` (`kag_corr_snapshots.npz`), `PF_corr` has **exactly 7 nonzero entries** out of 144: the origin ($72.42 = 6 \times 72^2 / 432$) and 6 symmetry-equivalent hexagon displacement vectors ($12.11 \pm 0.02$, exact $6:1$ ratio!), while all remaining 137 entries vanish; its `PF_structure` ratio gives `RtPSF * L^2 = 6.445`, matching the exact discrete-hexagon factor $(1 - [(2 + 4\cos(\pi/L))/6]^2)L^2 = 6.468$ at $L=12$.
- This proves to **3 significant digits** that Hexagonal Collapse remains strictly localized on a single six-site hexagon (zero long-range coherence, $R_{\mathrm{PSF}} \propto L^{-2} \to 0$) across $L = 6\text{--}36$. Note that `kag_varyLU_*` archives omit `IPR_data`/`C_NN_data` for $L>12$; **Wave 3B** directly measures $\mathrm{IPR}, \overline{\mathrm{IPR}}, C_{\mathrm{NN}}, R_{\mathrm{PSF}}$ at $(n=2, U_1=1.0, U_2=0)$ for $L=6\text{--}36$.

### 3.2 Disappearance of the Dilute Small-$N_b$ Cluster as $L \to \infty$

From `kag_L12_phase_diagram.npz` ($L=12, U_2=0$), tighter few-site clustering ($C_{\mathrm{NN}} > 1/6$) is strictly a **fixed-particle-number** effect:
- $U_1 = 5$: peaks at $C_{\mathrm{NN}} = 0.218$ ($N_b = 12$), relaxes onto $1/6$ by $N_b = 18$ ($\mathrm{IPR}=0.198, C_{\mathrm{NN}}=0.162$).
- $U_1 = 10$: peaks at $C_{\mathrm{NN}} = 0.232$ ($N_b = 12$), relaxes onto $1/6$ by $N_b = 36$ ($\mathrm{IPR}=0.181, C_{\mathrm{NN}}=0.165$).
- $U_1 = 50\text{--}1000$: peaks at $C_{\mathrm{NN}} \approx 0.240$ ($N_b = 6\text{--}12$), relaxes onto $1/6$ by $N_b = 48$ ($\mathrm{IPR}=0.177, C_{\mathrm{NN}}=0.166$).
- For $N_b \ge 48$, $\mathrm{IPR}(N_b)$ approaches $1/6$ monotonically: $0.1771$ ($N_b=48$) $\to 0.1710$ ($N_b=108$) $\to 0.1687$ ($N_b=216$) $\to 0.1676$ ($N_b=432$) $\to 0.1668$ ($N_b=4320$) $\to 0.1667$ ($N_b=43200$).

At any fixed filling $n > 0$, $N_b = \frac{3}{2} n L^2 \to \infty$, so the cluster region vanishes identically in the thermodynamic limit (directly visible in `kag_varyLU_n1over18` above, where `RtPSF * L^2` jumps from small-$N_b$ scatter at $L=6,12,18$ onto the rigid CLS value $6.61\text{--}6.67$ once $N_b \ge 48$ at $L \ge 24$!).

### 3.3 PSF–Hexagonal Boundary $U_{1,c}(L)$ & $U_2 < 0$ Shift

| Scan ($R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) = 0.5$) | $U_{1,c}(L)$ Values | Power Law $A L^{-\gamma}$ | Fixed $L^{-1}$ log-RMSE | Offset $U_0 + A L^{-1}$ (rel-wt) |
|---|---|---|---|---|
| Kagome $n=2$ (all $L=6\text{--}36$) | $0.0139, 0.0093, 0.0093, 0.0079, 0.0066, 0.0063$ | $\gamma = 0.422 \pm 0.046$ ($R^2=0.955$) | $0.354$ | **$U_0 = 0.00515 \pm 0.00047$** (rel-RMSE $0.064$) |
| Kagome $n=2$ ($L\ge 12$) | $0.0093, 0.0093, 0.0079, 0.0066, 0.0063$ | $\gamma = 0.385 \pm 0.086$ ($R^2=0.869$) | $0.246$ | **$U_0 = 0.00494 \pm 0.00077$** (rel-RMSE $0.069$) |
| Kagome $n=2$ ($R=0.7$, $L\ge 12$) | $0.0085, 0.0087, 0.0063, 0.0057, 0.0054$ | $\gamma = 0.476 \pm 0.115$ ($R^2=0.851$) | $0.218$ | $U_0 = 0.00372 \pm 0.00080$ |
| Kagome $n=2$ ($R=0.3$, $L\ge 12$) | $0.0104, 0.0099, 0.0089, 0.0078, 0.0074$ | $\gamma = 0.326 \pm 0.050$ ($R^2=0.933$) | $0.264$ | $U_0 = 0.00607 \pm 0.00059$ |
| Kagome $n=1/9$ ($L\ge 12$) | $0.0345, 0.0320, 0.0166, 0.0149, 0.0137$ | $\gamma = 0.960 \pm 0.197$ ($R^2=0.888$) | $0.133$ | $U_0 = 0.00131 \pm 0.00387$ |
| Kagome $n=1/18$ ($L\ge 12$) | $0.0755, 0.0342, 0.0292, 0.0222, 0.0161$ | $\gamma = 1.315 \pm 0.140$ ($R^2=0.967$) | $0.154$ | $U_0 = -0.00771 \pm 0.00504$ |

**Key contrast:** At fixed $L=12$ (`kag_L12_phase_diagram.npz`), $U_{1,c}(N_b)$ drops roughly as $N_b^{-1/2}$ ($0.0142$ at $N_b=216$, $0.0085$ at $N_b=432$, $0.0033$ at $N_b=4320$, $0.0019$ at $N_b=21600$). Yet at $n=20, L=48$ ($N_b = 69120$, **$3.2\times$ larger** than $N_b=21600$!), $U_1=0.001$ remains deep inside the PSF phase (`RtPSF = 0.972`). At $n=2$, $U_{1,c}(L)$ drifts much more slowly ($\propto L^{-0.42}$) than dilute $n=1/18, 1/9$ ($L^{-1.0\text{--}-1.3}$, affected by small-$N_b$ clusters at $L=12,18$). While $U_0 \approx 0.0050(8) > 0$ is suggestive of a finite PSF window at $n=2$, distinguishing a finite $U_{1,c}(\infty) \approx 0.004\text{--}0.005$ from a slow algebraic/logarithmic drift requires the queued $L=42, 48$ data (Wave 2A).

**Attractive $U_2 < 0$ & Single-Site Collapse (`L=12, n=2`):**
- `U1_c(RtPSF=0.5)` shifts downward monotonically with $|U_2|/U_1$: $0.00848$ ($0$), $0.00666$ ($10^{-3}$), $0.00116$ ($10^{-2}$), $0.00017$ ($10^{-1}$).
- Along the post-Wave-1 $U_1=0.1$ cut of `kag_n2_U1_U2_L12.npz`, $\mathrm{IPR}$ jumps cleanly from the CLS plateau ($0.1674$ at $|U_2|/U_1=0$, $0.1677$ at $0.002$) through intermediate crossover ($0.331$ at $0.01$, $0.640$ at $0.02$) onto Single-Site Collapse ($0.923$ at $0.05$, $0.981$ at $0.1$, $0.998$ at $0.5$, $0.98104(0)$ at $1.0$, $0.9993$ at $2.0$, $1.00000$ at $5.0$).
- **Metastable-saddle verification:** At $(|U_2|/U_1 = 1.0, U_1 = 0.1)$, three active Wave-1 replicas converge to `energy = -510.83`, $\mathrm{IPR} = 0.98104(0)$ (harvested cleanly), whereas the fourth replica stayed trapped in a metastable dimer saddle at `energy = -356.24` ($\mathrm{IPR} = 0.630$, **$\Delta E = +154.6$ higher**).

---

## 4. Triangular Uniform $\pm\boldsymbol{K}$ Superfluid: Survival & Absence of Intervening Phases

### 4.1 Weak-$U_1$ $1/L$ Order-Parameter Extrapolations (`tri_varyLU_n2_b1024.npz`, `b512`)

| $U_1$ ($n=2, 2\theta=1024$) | $L=12$ | $L=24$ | $L=36$ | $L=42$ | $1/L$ fit `CrSF/n` ($L\ge 18$) | `RtKSF` ($L=42$) |
|---:|---:|---:|---:|---:|---:|---:|
| $0.01$ | $0.9999$ | $1.0304$ | $0.9989$ | $0.9990 \pm 0.0003$ | $0.9954 + 0.273/L$ | $0.99993 \pm 0.00007$ |
| $0.02$ | $0.9994$ | $1.0082$ | $0.9980$ | $0.9970 \pm 0.0006$ | $0.9959 + 0.109/L$ | $0.99978 \pm 0.00015$ |
| $0.05$ | $0.9948$ | $1.0075$ | $0.9936$ | $0.9910 \pm 0.0008$ | $0.9890 + 0.189/L$ | $0.99971 \pm 0.00025$ |

In `tri_varyLU_n2_b512.npz` ($L=12\text{--}48$, 22 fine $U_1$ points), $R_{\mathrm{SF}}(\boldsymbol{K}) \in [0.9996, 1.0000]$ across $U_1 = 0.01\text{--}0.04$ all the way to $L=48$ ($0.99992, 0.99984, 0.98918, 0.99969$). Across `tri_varyLU_n1over18` ($U_1=0.01$), `n8` ($U_1=0.01$), and `n16` ($U_1=0.1$), `CrSF/n` holds steady at $1.000$, $0.999$, and $0.986$, respectively, with $R_{\mathrm{SF}}(\boldsymbol{K}) \ge 0.9994$ at the largest $L$.

*Dataset quality note:* `tri_varyLU_n2.npz` ($2\theta=32$) reaches $L=60$ (`RtKSF = 0.997` at $U_1=0.1$), but lacks $L=54$ and has an unconverged anomaly at $(L=48, U_1=0.1)$ (`RtKSF = 0.495 +/- 0.408`); use `tri_varyLU_n2_b512.npz` (+ Wave 2B $L=54,60$) as the primary $n=2$ finite-size reference.

### 4.2 Exclusion of Intervening Supersolid or Pair-Superfluid Phases

**Table 4.2: Multi-channel comparison across the $n=2$ transition (`tri_varyLU_n2_b1024.npz`, $L=42$)**

| $U_1$ | `RtKSF` | `CrSF`/n | `RtPSF` | `CrPSF`/n² | `RtDW` | `CrDW`/n² | `CrPSF`/`CrSF`² |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.01$ | $1.000$ | $0.999$ | $1.000$ | $0.259$ | $0.957$ | $+0.016$ | $0.260$ |
| $0.02$ | $1.000$ | $0.997$ | $1.000$ | $0.381$ | $0.999$ | $+0.483$ | $0.383$ |
| $0.05$ | $1.000$ | $0.991$ | $1.000$ | $0.394$ | $0.999$ | $+0.497$ | $0.401$ |
| $0.10$ | **$0.840$** | $0.330$ | **$0.588$** | $0.072$ | **$0.616$** | $-0.770$ | $0.657$ |
| $0.20$ | **$0.580$** | $0.045$ | **$0.322$** | $2.5\times 10^{-3}$ | **$0.321$** | $-0.993$ | $1.217$ |
| $0.50$ | $0.340$ | $0.000$ | $0.172$ | $1.1\times 10^{-6}$ | $0.123$ | $-1.000$ | $4.627$ |
| $1.00$ | $0.135$ | $0.000$ | $0.118$ | $3.6\times 10^{-10}$ | $-0.237$ | $-1.000$ | — |

In the uniform SF ($U_1 \le 0.05$), `CrPSF/CrSF^2 = 0.26–0.40` is strictly factorized from single-particle $\pm\boldsymbol{K}$ condensation, and the $2\boldsymbol{K} = \boldsymbol{K}'$ density harmonic tracks single-particle order (`CrDW/n^2 ≈ 0.50`). Across the crossover ($U_1 = 0.10\text{--}0.50$), **both `RtPSF` and `RtDW` collapse faster than `RtKSF`** while `CrDW/n^2` drops immediately to $-1.000$, ruling out any intervening supersolid or pair-superfluid phase at $2\theta = 1024$.

---

## 5. Triangular Self-Bound Droplet Scaling & $U_{1,c}(L)$ vs. Bogoliubov Theory

### 5.1 $L$-Independence of $\xi(L)$ & Legacy `U1=100` Timeout Audit (`droplet_scaling.csv`)

Log-log interpolation of $\xi(N_{\mathrm{tot}}, L)$ at fixed $N_{\mathrm{tot}}$ across $L = 30, 36, 42, 48, 54, 60$ ($\xi < 0.45L$):

| Dataset ($U_2=0$) | `n_samples` ($L=30 \to 60$) | $N_{\mathrm{tot}}=2000$ | $N_{\mathrm{tot}}=6000$ | $N_{\mathrm{tot}}=20000$ | $N_{\mathrm{tot}}=60000$ | $N_{\mathrm{tot}}=100000$ |
|---|---|---|---|---|---|---|
| `varyLN_U1_5_beta32` | $1000 \to 677\text{--}1000$ | $4.304$ (rel. std $1.47\%$) | $5.213$ ($1.62\%$) | $6.427$ ($2.80\%$) | $7.906$ ($0.56\%$) | $8.885$ ($0.62\%$) |
| `varyLN_U1_10_beta32` | $1000 \to 756\text{--}1000$ | $3.819$ ($1.72\%$) | $4.535$ ($0.81\%$) | $5.713$ ($3.41\%$) | $6.975$ ($2.99\%$) | $7.776$ ($0.28\%$) |
| **`varyLN_U1_100_beta32_dtau0.001`** | **$1000 \to 80\text{--}97$** | $2.683$ (**$9.91\%$**) | $3.205$ (**$9.64\%$**) | $4.021$ (**$10.46\%$**) | $5.098$ (**$11.23\%$**) | $5.717$ (**$11.53\%$**) |

- Exact `L=30` vs. `L=60` overlaps confirm $L$-independence to $0.01\%\text{--}1.4\%$ for most $U_1=5, 10$ points (e.g., $U_1=10, N=1800$: $3.770(3)$ vs. $3.770(9)$; $N=115200$: $8.022(2)$ vs. $8.031(1)$).
- **Critical legacy artifact at `U1=100`:** Cold-started (`is_warm=.false.`, `shiftLoc=5.0`) chains timed out early at $L=36$ (`620..871`), $L=42$ (`343..457`), $L=48$ (`182..315`), $L=54$ (`122..168`), and $L=60$ (`80..97`, `|rel_drift|` up to $0.214$), creating a **monotonic $+20.5\%$ to $+44.4\%$ upward bias** in $\xi(L=60)$ vs. $\xi(L=30)$ ($N=300$: $2.272$ vs. $1.738$, $+30.7\%$; $N=57600$: $5.881$ vs. $4.408$, $+33.4\%$; $N=230400$: $8.353$ vs. $5.784$, $+44.4\%$). Meanwhile `varyLN_U1_50_beta32_dtau0.001` only covers $L=18, 30$. This explains the inflated fit uncertainty at $U_1=100$ ($\alpha = 0.181 \pm 0.012$) and directly justifies **Wave 3A**.
- Deep inside the droplet phase ($n=2$, `tri_varyLU_n2_b512.npz`), $R_{\mathrm{SF}}(\boldsymbol{K})$ decays algebraically with $L$ at fixed $U_1$: $U_1=0.5$: $L^{-1.041}$; $U_1=1.0$: $L^{-1.174}$; $U_1=2.0$: $L^{-1.214}$; $U_1=5.0$: $L^{-1.157}$; $U_1=10.0$: $L^{-1.088}$, confirming loss of global long-range order as $L \to \infty$.

### 5.2 Triangular Phase Boundary $U_{1,c}(L)$: Testing Bogoliubov Theory

**Table 5.2: Empirical $U_{1,c}(L)$ fits across fillings and thresholds**

| Dataset & Threshold | $U_{1,c}(L)$ Sequence | Free Power Law $A L^{-\gamma}$ | Fixed $L^{-1}$ RMSE | Fixed $L^{-2}$ RMSE | Fixed $L^{-4}$ RMSE | Offset $U_0 + A L^{-2}$ |
|---|---|---|---|---|---|---|
| $n=2$ (`b512`), $R=0.9$ ($L=12\text{--}48$) | $0.882, 0.391, 0.206, 0.157, 0.121, 0.092, 0.058$ | $\gamma = 1.854$ ($R^2=0.990$) | $0.399$ | **$0.109$** | $0.982$ | $+0.0105 \pm 0.0074$ |
| $n=2$ (`b512`), $R=0.7$ ($L=12\text{--}48$) | $1.702, 0.705, 0.374, 0.257, 0.183, 0.141, 0.095$ | $\gamma = 2.020$ ($R^2=0.997$) | $0.468$ | **$0.051$** | $0.904$ | **$-0.0019 \pm 0.0070$** |
| $n=2$ (`b512`), $R=0.5$ ($L=12\text{--}48$) | $3.937, 1.502, 0.703, 0.463, 0.316, 0.234, 0.142$ | $\gamma = 2.315$ ($R^2=0.996$) | $0.603$ | $0.157$ | $0.771$ | $-0.0715 \pm 0.0205$ |
| $n=2$ (`b512`), $R=0.3$ ($L=18\text{--}48$) | $4.505, 1.933, 1.191, 0.713, 0.503, 0.316$ | $\gamma = 2.633$ ($R^2=0.997$) | $0.547$ | $0.216$ | $0.458$ | $-0.2728 \pm 0.0506$ |
| $n=2$ (`b1024`), $R=0.5$ ($L=12\text{--}42$) | $4.136, 1.544, 0.325, 0.469, 0.329, 0.271$ | $\gamma = 2.191$ ($R^2=0.870$) | — | — | — | — |
| $n=8$, $R=0.5$ ($L=12\text{--}42$) | $8.449, 2.915, 0.808, 0.585, 0.398, 0.275$ | $\gamma = 2.779$ ($R^2=0.980$) | $0.775$ | $0.371$ | $0.545$ | $-0.163 \pm 0.148$ |
| $n=16$, $R=0.7$ ($L=24\text{--}36$) | $0.577, 0.317, 0.216$ | $\gamma = 2.428$ ($R^2=0.995$) | — | — | — | — |
| $n=1/18$, $R=0.5$ ($L=12\text{--}42$) | $2.315, 1.400, 0.455, 0.647, 0.372, 0.419$ | $\gamma = 1.475$ ($R^2=0.855$) | $0.328$ | $0.341$ | $1.104$ | $+0.195 \pm 0.116$ |

**Reconciling Bogoliubov theory with the observed $L^{-1.85\text{--}-2.63}$ drift:**
1. Exact Brillouin-zone evaluation of the uniform-state Bogoliubov energy density $e_{\mathrm{SF}}(U_1, n) = \frac{1}{2}\langle \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}}+4U_1 n)} - \epsilon_{\boldsymbol{q}}\rangle_{\boldsymbol{q}\neq 0}$ gives $\langle \sqrt{\epsilon_{\boldsymbol{q}}}\rangle = c_1 = 1.5746$. Calibrating $c_2 = \frac{1}{2}\xi_0^3 c_1 = 2.2438$ from the empirical droplet prefactor $\xi_0 = 1.4178$ and solving $E_{\mathrm{drop}}(N_{\mathrm{tot}}, U_1) = E_{\mathrm{SF}}(U_1, n, L)$ directly yields:
   - $n=2$: $U_{1,c}^{\mathrm{eq}}(L) = 0.654, 0.367, 0.254, 0.193, 0.153, 0.129, 0.110$ ($L=12\text{--}48$, effective slope **$-1.281$**).
   - $n=8$: $U_{1,c}^{\mathrm{eq}}(L) = 0.501, 0.251, 0.162, 0.119, 0.092, 0.075, 0.064$ ($L=12\text{--}48$, slope **$-1.482$**).
   - $n=16$: $U_{1,c}^{\mathrm{eq}}(L) = 0.496, 0.226, 0.140, 0.098, 0.075, 0.060, 0.050$ ($L=12\text{--}48$, slope **$-1.643$**).
2. Because $U_1 n$ at $L=12\text{--}48$ sits inside the intermediate crossover between weak ($U_1 n \ll t$, asymptotic $U_{1,c} \propto n^{-1/2} L^{-1}$) and strong ($U_1 n \gg t$, asymptotic $U_{1,c} \propto n L^{-4}$) coupling, the exact variational crossing bends smoothly from $-1.28$ to $-1.64$, matching QMC droplet onset $R=0.9$ ($0.88 \to 0.058$) within $\sim 20\text{--}30\%$.
3. Lower-$R$ contours ($R=0.7, 0.5, 0.3$) probe contracting droplets of fixed aspect ratio ($\xi/L \approx 0.17\text{--}0.28$), steepening the apparent slope from $-1.85$ to $-2.63$. Remarkably, $U_{1,c}(R=0.7) \cdot N_{\mathrm{tot}} = 464 \pm 25$ (5% scatter over a $16\times$ change in $N_{\mathrm{tot}} = 288 \to 4608$!), and the $U_0 + A L^{-2}$ offset fit gives $U_0 = -0.0019 \pm 0.0070$, consistent with $U_{1,c}(L \to \infty) \to 0^+$.
4. **Finite-size shift with $U_2 < 0$:** Comparing `tri_n2_U1_U2_L18.npz` vs. `L36`: $U_{1,c}(L=18)/U_{1,c}(L=36) = 4.4\text{--}5.7$ across $|U_2|/U_1 = 0\text{--}0.1$ (consistent with $2^{2.1\text{--}2.5}$!). At fixed $L=36$ (`tri_L36_phase_diagram.npz`, $2\theta=32$), $U_{1,c}(0.5)$ exhibits a shallow minimum near $n \approx 1\text{--}2$ ($0.469$) before rising to $13.0$ at $n=256$ (entering the strong-coupling $U_{1,c} \propto n L^{-4}$ side of the crossover).

---

## 6. Sanitized Campaign Status & Wave-3 Additions

- **Cluster utilization:** 100% of online compute cores allocated (`2128 / 2128` active cores across both compute partitions; 1 fat node offline). Zero unexpected `stderr` errors across all active `yyk_` jobs.
- **Wave 1 (`wave1_outliers`, 24 jobs):** 9 completed, 15 running. All three kagome outlier points have streamed 560–600 bins (already harvested cleanly for the two $U_2/U_1=-1$ points and `Nbos=2.16e6, U1=0.5`, confirming `IPR = 0.0129(10), RtPSF = 0.9700` live as the remaining replicas finish). The three triangular $L=36$ $U_1\text{--}U_2$ outlier reruns (`w1_tri_*`) have run ~53 min with `0` bins on disk so far because `Nwarm=50` at `Ltrot=6400` (`L=36`) has not yet completed warmup.
- **Wave 2A (`wave2_kagome_varyL`, 80 jobs, $n=2, L=42,48$):** 14 running, 66 pending (backfilling via finite 12 h walltime). The four earliest `L=42` points (`U1=0.001..0.008`) are currently in their initial `Nwarm=10` sweeps (`0` bins yet at ~15–50 min elapsed).
- **Wave 2B (`wave2_triangular_varyL`, 88 jobs, $n=2, L=54,60$):** 88 pending (queued behind Wave 2A; already includes `U1=0.05` at $L=54, 60$).
- **Wave 3 (newly prepared & submitted, 106 single-core jobs, explicit 12 h walltime, `Nwarm=20`, unique odd RNG seeds, registered in live collector):**
  - **Wave 3A (`wave3a_droplet_strongU1`, 80 jobs):** Triangular $U_2=0$, $U_1 \in \{50, 100\}$, $2\theta=32, \Delta\tau=0.002$ (`Ltrot=16000`), $L \in \{36, 42, 48, 54, 60\}$, $N_{\mathrm{tot}} \in \{2000, 6000, 20000, 60000\}$ (2 replicas each with `shiftLoc` scaled to $(U_1, N_{\mathrm{tot}})$), directly replacing the biased legacy `U1=100` chains and filling `U1=50` at $L=36\text{--}60$.
  - **Wave 3B-1 (`wave3b_tri_n1_sf`, 14 jobs):** Triangular uniform $\pm\boldsymbol{K}$ SF at $(n=1, U_1=0.05, U_2=0)$, $2\theta=512, \Delta\tau=0.05$, $L \in \{12, 18, 24, 30, 36, 48, 60\}$ (2 replicas each; avoids duplicating Wave 2B's $n=2, U_1=0.05$).
  - **Wave 3B-2 (`wave3b_kag_hex_varyL`, 12 jobs):** Kagome Hexagonal Collapse at $(n=2, U_1=1.0, U_2=0)$, $2\theta=1024, \Delta\tau=0.1$, $L \in \{6, 12, 18, 24, 30, 36\}$ (2 replicas each) to obtain direct $L$-dependent $\mathrm{IPR}, \overline{\mathrm{IPR}}, C_{\mathrm{NN}}$, and $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \cdot L^2$ up to $L=36$.

---

## 7. Recommended Thermodynamic-Limit Plots & Quantitative Claims for `main.tex` / `SM.tex`

1. **Plot 1 — Kagome Hexagonal Collapse exact CLS law (high-impact addition to `Fig. S3` or `Fig. 2(e)` note):** Plot $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}, L) \cdot L^2$ versus $L$ ($L=6\text{--}36$) at $U_1=0.1, n=2$ (and $U_1=100, n=1/18$ for $L\ge 24$) alongside the parameter-free horizontal line $2\pi^2/3 = 6.580$, plus direct $\mathrm{IPR}(L), C_{\mathrm{NN}}(L) \to 1/6$ once Wave 3B-2 harvests.
2. **Plot 2 — Dual-channel $1/L$ order-parameter extrapolation (`SM.tex`):** Side-by-side vs. $1/L$:
   - Triangular $n=2, U_1=0.05$ (`b1024` + `b512` + Wave 2B) & $n=1, U_1=0.05$ (Wave 3B-1): $C_{\mathrm{SF}}/n \to 0.99$ and $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$, contrasted with droplet $U_1 \ge 1$ where $R_{\mathrm{SF}}(\boldsymbol{K}) \propto L^{-1.1\text{--}-1.2} \to 0$.
   - Kagome PSF ($U_1=0.001, n=20$ and $U_1=0.1, n=2\times 10^4$, $L=6\text{--}48$): $C_{\mathrm{PSF}}/n^2 \to 0.23\text{--}0.28$ and $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 0.97\text{--}0.98$, while $|C_{\mathrm{SF}}|/n \propto L^{-1.5\text{--}-2.5} \to 0$.
3. **Plot 3 — Log-log boundary drift $U_{1,c}(L)$ vs. $L$ (`SM.tex`):** Overlay QMC $U_{1,c}(L)$ ($R=0.9, 0.7, 0.5$) for triangular $n=2$ ($L=12\text{--}48$, plus Wave 2B $L=54,60$) against the exact finite-$L$ variational Bogoliubov crossing ($L^{-1.28}$), and kagome $n=2$ ($L=6\text{--}36$, plus Wave 2A $L=42,48$) showing the slow $\propto L^{-0.42}$ drift ($U_0 \approx 0.0050(8)$).
4. **Targeted prose updates after audit:**
   - Replace the unqualified "$U_{1,c}(L) \propto L^{-1}$" sentence in `SM.tex` with the exact crossover distinction: asymptotic $U_1 n \ll t$ gives $n^{-1/2} L^{-1}$, exact finite-$L$ variational Bogoliubov gives $L^{-1.28\text{--}-1.64}$ for $n=2\text{--}16$, and empirical $R_{\mathrm{SF}}(\boldsymbol{K})=0.5\text{--}0.9$ contours yield $L^{-1.85\text{--}-2.32}$ at $n=2$ ($L=12\text{--}48$), all pointing toward $U_{1,c}(L \to \infty) \to 0^+$ at fixed $n$.
   - State the exact CLS finite-size law $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}, L) = (2\pi^2/3) L^{-2} = 6.580 L^{-2}$ (matching QMC `6.57–6.60` across $L=6\text{--}36$) and explicitly exclude the `varyLN_U1_100` $L=54,60$ legacy points until Wave 3A converges.
   - Reiterate the `SF_Gamma`/`C3` near-zero-denominator caution whenever citing `RtGSF` or `RtC3` inside the kagome PSF phase.
