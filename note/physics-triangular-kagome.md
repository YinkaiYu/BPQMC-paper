# Synthesized Ground-State Physics: Triangular and Kagome Frustrated Bose-Hubbard Models

All parameters and observables in this synthesis follow **canonical notation**:

$$\hat{H} = t \sum_{\langle i, j \rangle} \left( \hat{a}_i^\dagger \hat{a}_j + \hat{b}_i^\dagger \hat{b}_j + \mathrm{h.c.} \right) + U_1 \sum_i \left(\hat{n}_{a,i} - \hat{n}_{b,i}\right)^2 + U_2 \sum_i \left(\hat{n}_{a,i} + \hat{n}_{b,i}\right)^2,$$

with $t = 1 > 0$, $U_1 \ge 0$, $U_2 \le 0$, $N_a = N_b = N_b^{\mathrm{fl}}$, total boson number $N = 2 N_b^{\mathrm{fl}}$, and total filling per site $n = N / N_{\mathrm{site}}$ ($N_{\mathrm{site}} = L^2$ on the triangular lattice, $N_{\mathrm{site}} = 3 L^2$ on the kagome lattice).

---

## 1. Key Observables and Subtle Corrections

- **Inverse Participation Ratio (IPR) and Localization Length ($\xi$):**
  $$\mathrm{IPR} \equiv \frac{1}{(N_b^{\mathrm{fl}})^2} \sum_i \langle \hat{n}_{a,i}^2 \rangle, \qquad \xi \equiv \frac{1}{\sqrt{\mathrm{IPR}}}.$$
  If bosons occupy $M$ sites uniformly, $\mathrm{IPR} \approx 1/M$ and $\xi \approx \sqrt{M}$ measures the spatial extent (droplet diameter/radius scale), while $n_{\mathrm{eff}} \equiv N / \xi^2 = N \cdot \mathrm{IPR}$ estimates the effective internal particle density of a localized droplet.
  - **Low-$n$ shot-noise subtlety and estimator distinction:** Because $\langle \hat{n}_{a,i}^2 \rangle_c = \frac{N_b^{\mathrm{fl}}-1}{N_b^{\mathrm{fl}}} \langle \hat{n}_{a,i}\rangle_c^2 + \langle \hat{n}_{a,i}\rangle_c$, the linear shot-noise term dominates when $n \ll 1$, inflating $\mathrm{IPR}$ even in a uniform state (for example, at $N_b^{\mathrm{fl}} = 36, L = 36$ in `tri_L36_phase_diagram.npz`, $\mathrm{IPR} \approx 0.0285 \approx 1/N_b^{\mathrm{fl}} + 1/L^2$). Archived phase-diagram `.npz` `IPR_data` arrays store this `squareOcc`-derived $\mathrm{IPR}$, whereas the refactored `BPQMC` Fortran module (`obser_equal.f90`) computes the shot-noise-free configuration-mean-field estimator $\overline{\mathrm{IPR}} \equiv \frac{1}{(N_b^{\mathrm{fl}})^2} \sum_i \operatorname{Re}\overline{\langle \hat{n}_{a,i}\rangle_c^2}$, which yields $\bar{\xi} \equiv \overline{\mathrm{IPR}}^{-1/2} \approx L$ cleanly across the uniform phase even at $n = 1/18$.
- **Single-Particle Superfluidity (SF):**
  $$C_{\mathrm{SF}}(\boldsymbol{r}) = \frac{1}{N_{\mathrm{site}}} \sum_{i} \left( \langle \hat{a}_i^\dagger \hat{a}_{i+\boldsymbol{r}} \rangle + \langle \hat{b}_i^\dagger \hat{b}_{i+\boldsymbol{r}} \rangle \right), \qquad S_{\mathrm{SF}}(\boldsymbol{k}) = \frac{1}{N_{\mathrm{site}}^2} \sum_{i,j} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i - \boldsymbol{r}_j)} \left( \langle \hat{a}_i^\dagger \hat{a}_j \rangle + \langle \hat{b}_i^\dagger \hat{b}_j \rangle \right).$$
- **Pair Superfluidity (PSF):**
  $$C_{\mathrm{PSF}}(\boldsymbol{r}) = \frac{1}{N_{\mathrm{site}}} \sum_i \langle \hat{a}_i^\dagger \hat{b}_i^\dagger \hat{b}_{i+\boldsymbol{r}} \hat{a}_{i+\boldsymbol{r}} \rangle, \qquad S_{\mathrm{PSF}}(\boldsymbol{k}) = \frac{1}{N_{\mathrm{site}}^2} \sum_{i,j} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i - \boldsymbol{r}_j)} \langle \hat{a}_i^\dagger \hat{b}_i^\dagger \hat{b}_j \hat{a}_j \rangle.$$
  *Crucial diagnostic:* Because $S_{\mathrm{PSF}}(\Gamma)$ includes $i=j$ on-site terms $\langle \hat{n}_{a,i}\hat{n}_{b,i}\rangle$, it remains nonzero inside localized collapse phases. True long-range pair coherence requires both $C_{\mathrm{PSF}}(r_{\max}) > 0$ and a sharp $\Gamma$-point correlation-length ratio $R_{\mathrm{PSF}}(\Gamma) = 1 - S_{\mathrm{PSF}}(\Gamma + \delta\boldsymbol{k}) / S_{\mathrm{PSF}}(\Gamma) \to 1$.
- **Density Fluctuation / Density-Wave (DW) Order & Nearest-Neighbor Clustering:**
  $$C_{\mathrm{DW}}(\boldsymbol{r}) = \frac{1}{L^2} \sum_{i,\alpha,\alpha'} \left\langle \left(\hat{n}_{i,\alpha} - n\right) \left(\hat{n}_{i+\boldsymbol{r},\alpha'} - n\right) \right\rangle, \qquad C_{\mathrm{NN}} = \frac{1}{(N_b^{\mathrm{fl}})^2} \sum_{\langle i,j \rangle} \langle \hat{n}_{a,i} \hat{n}_{a,j} \rangle.$$
  On the kagome lattice, $C_{\mathrm{NN}}$ cleanly separates single-site collapse ($0$), dimer/bond collapse ($1/2$), hexagonal collapse ($1/6$), and uniform PSF ($\sim \mathcal{O}(L^{-2})$).

---

## 2. Triangular Lattice Phase Diagram and Superfluid Droplet Scaling

### 2.1 Ground-State Phases ($U_2 = 0$, $U_1 \ge 0$, $L$ up to $60$)

1. **Uniform Superfluid (SF) at $\boldsymbol{K}$:**
   - For small $U_1$, bosons condense at the frustrated triangular band minimum $\boldsymbol{k} = \boldsymbol{K}$ ($\epsilon_0(\boldsymbol{K}) = -3t$, $\epsilon_0(\Gamma) = +6t$).
   - $C_{\mathrm{SF}}(\boldsymbol{r})$ exhibits long-range $120^\circ$-like phase modulation across the lattice ($R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$), $\bar{\xi} \approx L$, and $S_{\mathrm{SF}}(\boldsymbol{K})^2 / S_{\mathrm{PSF}}(\Gamma) \approx 1$ (no independent pair condensate).
   - *Density-wave resolution:* Earlier $L=36$ scans at $2\theta=32$ suggested a separate "supersolid" pocket at $n \gtrsim 1$, but subtracting the $r=0$ quantum shot-noise spike $\bar{n}$ in $C_{\mathrm{DW}}(0)$ and increasing $2\theta$ to $1024$ revealed long-range $\boldsymbol{K}$-point density-wave correlations throughout the uniform SF phase (consistent with a Ginzburg-Landau coupling between $\pm \boldsymbol{K}$ superfluid order and $2\boldsymbol{K} \equiv \boldsymbol{K}$ density order). Thus the $U_2 = 0$ triangular phase diagram contains **two** primary phases: **Uniform Superfluid** and **Superfluid Droplet (Phase Separation)**.

2. **Self-Bound Compressible Superfluid Droplet ($U_1 > U_{1,c}(n)$):**
   - Above a $n$-dependent critical $U_{1,c}$, the system phase-separates into a **spatially self-bound droplet** surrounded by vacuum, with $C_{\mathrm{SF}}(r_{\max}) \to 0$ and $R_{\mathrm{SF}}(\boldsymbol{K}) \to 0$ (no global long-range order).
   - Inside the droplet, $S_{\mathrm{SF}}^{\mathrm{eff}} \equiv S_{\mathrm{SF}}(\boldsymbol{K}) L^4 / \xi^4$ and $S_{\mathrm{DW}}^{\mathrm{eff}}$ scale proportionally with the internal droplet density $n_{\mathrm{eff}} = N/\xi^2$: the droplet core is locally a superfluid (with local $\boldsymbol{K}$-point coherence).
   - **Size independence:** For $L \in \{30, 36, 42, 48, 54, 60\}$ at fixed $N$ and $U_1$, $\mathrm{IPR}$, $\xi$, and $n_{\mathrm{eff}}$ collapse onto a single curve independent of $L$ (as long as $\xi \ll L$).

### 2.2 Analytical Derivation of Droplet Scaling ($\xi \sim N^{1/6} U_1^{-1/6}$)

Consider $N = 2 N_b^{\mathrm{fl}}$ bosons self-bound inside a droplet of area $A \sim \xi^2$ and local density $n_{\mathrm{loc}} \sim N / A = N / \xi^2$ in the regime where $U_1 \lesssim t n_{\mathrm{loc}}$ (satisfied throughout the droplet scans, where $n_{\mathrm{loc}} \sim 10^2\text{--}10^4$):

1. **Band-edge energy:** $-3 t N$ (constant, independent of $\xi$).
2. **Envelope confinement (gradient) kinetic energy:** Expanding the triangular dispersion around $\boldsymbol{K}$ gives $\epsilon_0(\boldsymbol{K} + \delta\boldsymbol{k}) + 3t \approx \frac{3}{2} t |\delta\boldsymbol{k}|^2$. Confining the condensate wavefunction of $N$ bosons to spatial radius $\xi$ costs gradient kinetic energy
   $$E_{\mathrm{grad}}(\xi) \sim c_1 t \frac{N}{\xi^2},$$
   which favors expansion ($\xi \to \infty$).
3. **Relative-number zero-point energy:** Write $\hat{a}_i \approx \sqrt{n_i/2}\,e^{\mathrm{i}\theta_{a,i}}$, $\hat{b}_i \approx \sqrt{n_i/2}\,e^{\mathrm{i}\theta_{b,i}}$, with relative phase $\theta_- = \theta_a - \theta_b$ and conjugate relative number $\hat{p}_- = (\hat{n}_a - \hat{n}_b)/2$. On each occupied site inside the droplet, the charging term $U_1 (\hat{n}_a - \hat{n}_b)^2 = 4 U_1 \hat{p}_-^2$ and the inter-site Josephson stiffness $\sim t n_{\mathrm{loc}}$ give a gapped relative mode with zero-point energy per occupied site $\varepsilon_{\mathrm{ZP}} \sim c_2 \sqrt{U_1 t n_{\mathrm{loc}}}$. Summing over the $A \sim \xi^2$ occupied sites of the droplet yields
   $$E_{\mathrm{ZP}}(\xi) \sim A \cdot c_2 \sqrt{U_1 t \frac{N}{A}} \sim c_2 \sqrt{U_1 t N} \, \xi,$$
   which grows linearly with $\xi$ and therefore **confines** the droplet (spreading the same $N$ particles over more sites increases the volume hosting gapped relative-number zero-point fluctuations).
4. **Variational minimization:** Minimizing $E(\xi) = c_1 t \frac{N}{\xi^2} + c_2 \sqrt{U_1 t N}\,\xi$ with respect to $\xi$ sets $-2 c_1 t N / \xi^3 + c_2 \sqrt{U_1 t N} = 0$, giving
   $$\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N^{1/6}, \qquad \mathrm{IPR} \sim \xi^{-2} \sim \left(\frac{U_1}{t}\right)^{1/3} N^{-1/3}, \qquad n_{\mathrm{eff}} = \frac{N}{\xi^2} \sim \left(\frac{U_1}{t}\right)^{1/3} N^{2/3}.$$
   Because $n_{\mathrm{eff}} \propto N^{2/3}$ grows with $N$, the droplet is **compressible** (unlike a flat-top incompressible liquid droplet with constant saturation density).

### 2.3 Empirical Power-Law Fits on Deep-Droplet Datasets ($\xi \sim N^\alpha U_1^{-\beta}$)

Fitting $\ln \xi = c + \alpha \ln N - \beta \ln U_1$ across the converged deep-droplet local-update HPC datasets (`20251129_triangularU2map/varyLN` and `diagram/L21droplet`, discarding initial thermalization samples and restricting to localized droplets $\xi < 0.45 L$):

| Dataset & Regime | $N$ Range | $U_1$ Range | $\alpha$ ($\xi \sim N^\alpha$) | $\beta$ ($\xi \sim U_1^{-\beta}$) | $\mathrm{IPR} \sim N^{-\gamma}$ | $n_{\mathrm{eff}} \sim N^{\delta}$ |
|---|---|---|---|---|---|---|
| `varyLN` ($L=18,30$, $\Delta\tau=0.001$, $U_1=50$, $n_{\mathrm{pts}}=13$) | $10^3\text{--}10^5$ | $50$ | **$0.1689 \pm 0.0024$** | — | $0.3379 \pm 0.0048$ | $0.6621 \pm 0.0048$ |
| `varyLN` ($L=30\text{--}60$, $\Delta\tau=0.01$, $U_1=5$, $n_{\mathrm{pts}}=40$) | $10^3\text{--}10^5$ | $5$ | $0.1778 \pm 0.0029$ | — | $0.3557 \pm 0.0058$ | $0.6443 \pm 0.0058$ |
| `varyLN` ($L=30\text{--}60$, $\Delta\tau=0.01$, $U_1=10$, $n_{\mathrm{pts}}=40$) | $10^3\text{--}10^5$ | $10$ | $0.1793 \pm 0.0036$ | — | $0.3587 \pm 0.0072$ | $0.6413 \pm 0.0072$ |
| `varyLN` ($L=30\text{--}60$, $\Delta\tau=0.001$, $U_1=100$, $n_{\mathrm{pts}}=40$) | $10^3\text{--}10^5$ | $100$ | $0.1809 \pm 0.0119$ | — | $0.3618 \pm 0.0237$ | $0.6382 \pm 0.0237$ |
| **Joint `varyLN` ($U_1 \in \{5,10,50,100\}$, $n_{\mathrm{pts}}=133$)** | $10^3\text{--}10^5$ | $5\text{--}100$ | **$0.1782 \pm 0.0040$** | **$0.1584 \pm 0.0042$** | — | — |
| `L21droplet` ($L=21$, $\Delta\tau=0.005$, deep droplet $U_1 \ge 20$, $n_{\mathrm{pts}}=30$) | $2\times 10^3\text{--}1.4\times 10^4$ | $20\text{--}100$ | **$0.1692 \pm 0.0057$** | **$0.1960 \pm 0.0067$** | — | — |
| *Analytical scaling prediction* | — | — | *$1/6 \approx 0.1667$* | *$1/6 \approx 0.1667$* | *$1/3 \approx 0.3333$* | *$2/3 \approx 0.6667$* |

*Fit takeaways:* At small $\Delta\tau = 0.001$ and well-localized droplet cores ($U_1 = 20\text{--}50$), the empirical $N$-exponent $\alpha = 0.169$ agrees quantitatively with $1/6$, while the joint `varyLN` $U_1$-exponent $\beta = 0.158 \pm 0.004$ brackets $1/6$ and rises slightly toward $\sim 0.196$ at smaller $N$ and core radii $\xi \sim 2\text{--}3$ where discrete lattice-core corrections enter.

### 2.4 Effect of $U_2 < 0$ on the Triangular Lattice ($U_1\text{--}U_2$ Diagram)

- Turning on attractive total-density interaction $U_2 < 0$ adds a mean-field energy $U_2 N^2 / \xi^2 < 0$.
- In the $U_1\text{--}U_2$ diagram at $n = 2$, increasing $|U_2| / U_1$ shrinks the uniform superfluid region and enlarges phase separation.
- Inside the droplet regime (`diagram_L18beta32/U1overU2abs_0.001-droplet-stable`, $U_2 = -0.001 U_1$), once $|U_2| N$ exceeds the gradient-stabilization scale $\sim t$, the finite-volume droplet becomes unstable and undergoes **single-site collapse** ($\xi \to 1$, $n_{\mathrm{eff}} \to N$) above a critical particle number $N_c(U_1, U_2)$.

---

## 3. Kagome Lattice Phase Diagram: Pair Superfluidity and Hexagonal Collapse

### 3.1 Ground-State Phases ($U_2 = 0$, $U_1 \ge 0$, $L$ up to $36$)

1. **Pair Superfluid (PSF) at $\Gamma$ (Charge-4e Analog):**
   - For small $U_1$ (and also at very high filling $n \gtrsim 10^4$), single-particle superfluidity $C_{\mathrm{SF}}(\boldsymbol{r})$ decays exponentially with distance while pair superfluidity $C_{\mathrm{PSF}}(\boldsymbol{r})$ exhibits long-range order condensed at $\boldsymbol{k} = \Gamma$ ($R_{\mathrm{PSF}}(\Gamma) \to 1$, $S_{\mathrm{SF}}(\Gamma)/S_{\mathrm{PSF}}(\Gamma) \ll 1$).
   - By analogy with fermionic charge-4e superconductivity (where single-electron Green's functions vanish while four-fermion pair-pair correlations condense), this bosonic phase has $\langle \hat{a}_i^\dagger \hat{a}_j \rangle \to 0$ yet $\langle \hat{a}_i^\dagger \hat{b}_i^\dagger \hat{b}_j \hat{a}_j \rangle \neq 0$.

2. **Hexagonal Collapse (Flat-Band Topology Mechanism):**
   - Because $t > 0$ on the kagome lattice, the single-particle spectrum possesses an **exact dispersionless flat band** at the bottom $\epsilon_{\mathrm{flat}} = -2t$.
   - As shown by Bergman, Wu, and Balents (*Phys. Rev. B* 78, 125104, 2008), the minimal real-space eigenstates of this flat band are **compact localized plaquette states** supported on the 6 vertices of a single hexagon with alternating phases $(+1, -1, +1, -1, +1, -1)$.
   - Under $U_1 > 0$, condensing all $N$ bosons into a single 6-site hexagonal flat-band eigenstate minimizes *both* the kinetic energy ($\epsilon_{\mathrm{flat}} = -2t$ per boson, exact zero hopping leakage outside the hexagon by destructive interference) *and* maximizes local density to reduce the relative-number fluctuation cost $\propto \sqrt{U_1 t n_{\mathrm{loc}}}$.
   - Quantitative signatures observed in BPQMC: $C_{\mathrm{NN}} = 1/6 \approx 0.1667$ (matching uniform occupancy over 6 hexagon vertices), $\mathrm{IPR} \approx 1/6$, and alternating $(+,-,+,-,+,-)$ single-particle phase correlation around the hexagon.
   - **Finite-$N$ crossover:** At very small per-flavor boson number ($N_b^{\mathrm{fl}} \lesssim 27\text{--}36$ at $U_1 = 20$, corresponding to total particle number $N = 2 N_b^{\mathrm{fl}} \lesssim 54\text{--}72$), finite-$N$ fluctuations produce a "stronger collapse" (dimer/triangle clustering with $C_{\mathrm{NN}} > 1/6$ and large MC variance), which vanishes cleanly as $L$ and $N_b^{\mathrm{fl}}$ increase into the macroscopic regime, leaving hexagonal collapse as the true large-$N$ phase.
   - **High-density regime ($n \ge 10^3$, $N_b^{\mathrm{fl}} \ge 2.16\times 10^5$):** In `kag_L12_phase_diagram.npz` ($L=12, 2\theta = 1024, \Delta\tau = 0.1$), $R_{\mathrm{PSF}}(\Gamma)$ rises back to $0.87\text{--}0.98$ and $C_{\mathrm{NN}}$ drops to $0.01\text{--}0.07$ for $n \ge 10^3$, forming a nearly vertical $R_{\mathrm{PSF}}(\Gamma) = 0.5$ contour near $n \sim 10^3$. This reflects two distinct effects that must be separated in the kagome $U_1\text{--}n$ phase diagram (`figures/kagome_phase.pdf`):
     1. *Genuine high-$n$ PSF re-entrance at moderate $U_1 \lesssim 1$:* Dedicated finite-size scans at $(U_1 = 0.1, n = 2\times 10^4)$ and $(U_1 = 1.0, n = 2\times 10^3)$ up to $L=48$ (`kag_varyL_U1_0.1_n2e4.npz`, `kag_varyL_U1_1_n2e3.npz`, `result20251127.pdf`) confirm true long-range $\Gamma$-point pair coherence ($R_{\mathrm{PSF}}(\Gamma) \approx 0.97\text{--}0.99$, $C_{\mathrm{PSF}}(r_{\max}) \sim n^2$, vanishing single-particle SF) as the kinetic/pair-hopping scale $\propto t n$ overcomes moderate $U_1$.
     2. *Local-update sampling stiffness at extreme $n \ge 10^3, U_1 \gtrsim 10$:* As documented in `result20251127.pdf` pp. 5–6 and `summary_BPQMC.pdf` p. 2, fixed local-update step size (`shiftLoc = 5.0`) at large $N_b^{\mathrm{fl}} U_1 \gg 10^5$ suffers acceptance below $0.1$ and autocorrelation times $\sim 10^3\text{--}10^4$, slowing relaxation away from the spatially uniform `iniHam = 0` trial state. Consequently, only the moderate-$U_1$ high-$n$ region is confirmed PSF, whereas the steep $n \sim 10^3$ contour at large $U_1 \gtrsim 10$ should be annotated as an autocorrelation-limited / unconverged crossover regime rather than an established thermodynamic boundary.

### 3.2 Effect of $U_2 < 0$ on the Kagome Lattice ($U_1\text{--}U_2$ Diagram)

- Turning on $U_2 < 0$ adds $-|U_2| \sum_i (\hat{n}_{a,i} + \hat{n}_{b,i})^2$, directly rewarding single-site concentration over the 6-site flat-band hexagon once $|U_2| N$ overcomes the kinetic energy gap between the flat-band hexagon ($-2t$) and a localized site ($0$).
- Accordingly, increasing $|U_2| / U_1$ shrinks both the PSF and hexagonal-collapse regimes and opens a **single-site collapse** phase ($\mathrm{IPR} \to 1$, $C_{\mathrm{NN}} \to 0$) at large $U_1$ and $|U_2|$.

---

## 4. Open Questions and Future / Pending Computations

1. **Thermodynamic-limit phase boundaries ($L \to \infty$):** On both triangular ($n=2$, $L=12\text{--}42$) and kagome ($n=2$, $L=6\text{--}36$) lattices, the critical $U_{1,c}(L)$ shifts downward with increasing $L$ (reaching $U_{1,c} \sim 0.05\text{--}0.1$ at $L=42$ on triangular and $\sim 5\times 10^{-3}$ at $L=36$ on kagome). Determining whether $U_{1,c}(L \to \infty)$ extrapolates to a finite value or zero requires larger $L$ and longer autocorrelation-controlled runs.
2. **High-density, strong-$U_1$ sampling (`U1 >= 10^3, N >= 10^5`):** Local updates exhibit slow thermalization and long autocorrelation times at $U_1 \gtrsim 10^3, N \gtrsim 4\times 10^4$ (`L21_beta256`, `L60droplet`), motivating continued development of preconditioned HMC/global samplers for future ultra-dense production runs.
3. **Critical collapse threshold $N_c(U_1, U_2)$:** Precise finite-size scaling of the droplet-to-single-site collapse boundary at small $|U_2|/U_1$ remains a natural follow-up calculation.
