# Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`main.tex`](../main.tex). Highlight any sentence or formula to leave inline comments; canonical edits are applied to `main.tex`, compiled to `pdf/main.pdf`, and refreshed via `scripts/sync-review.py` (see [`review/README.md`](README.md)).*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Baseline:** initial — Clean baseline — zero diff highlights.

---

## Review Map

- Abstract
- Introduction
- Fixed-Number Vector Projection
- Time-Reversal Symmetry Criterion
- Frustrated Two-Flavor Bose-Hubbard Model
- Triangular-Lattice Droplet Scaling
- Kagome Flat-Band Collapse and Pair Superfluidity
- Concluding Remarks
- Acknowledgments
- Data availability
- Code availability

---

## Abstract

Unbiased zero-temperature simulation of strongly interacting frustrated bosons remains a central challenge in quantum many-body physics, because geometrical frustration induces severe sign problems in local world-line algorithms while generic bosonic overlaps require intractable matrix permanents. Here we introduce a sign-problem-free bosonic projector quantum Monte Carlo framework at fixed particle number using product trial condensates that remain closed under one-body imaginary-time propagation. This algebraic closure collapses many-boson overlaps, equal-time correlations, and local updates onto $N$-component single-particle vector operations at $O(N_{\tau} N^{2})$ sweep cost, removing matrix inversions and chemical-potential restrictions altogether. We rigorously prove that antiunitary time-reversal symmetry with $\Theta^{2}=+I$ guarantees strictly non-negative configuration weights both for single-orbital trial states at even boson number and for general two-orbital bosonic permanents at arbitrary particle number. Large-scale simulations of frustrated two-flavor Bose-Hubbard models reveal compressible self-bound superfluid droplets obeying universal $N_{\mathrm{tot}}^{1/6}$ size scaling on the triangular lattice and flat-band hexagonal collapse competing with pair superfluidity on the kagome lattice.

---

## Introduction

Geometrical frustration and strong interactions drive a remarkable spectrum of zero-temperature bosonic phases, encompassing supersolids, self-bound quantum droplets, chiral superfluids, fractional quantum Hall liquids, and quantum spin liquids [1–16]. Advances in ultracold atoms, dipolar gases, and Rydberg arrays now realize these frustrated Bose-Hubbard models directly with single-site control [17–32]. Yet accessing unbiased ground states on large two-dimensional lattices remains a formidable bottleneck. Tensor-network and variational wave-function approaches achieve remarkable precision on quasi-one-dimensional cylinders and variational manifolds [33–44], whereas scalable world-line and stochastic-series-expansion quantum Monte Carlo (QMC) methods [45–51] construct statistical weights from local Hamiltonian matrix elements. When hopping amplitudes frustrate closed loops, destructive interference generates negative weights and an exponential sign problem [52–60], leaving sign-free local-basis exceptions confined to specialized dimer and spin geometries [61–65].

Auxiliary-field QMC replaces local matrix-element weights with global traces over Hubbard-Stratonovich (HS) decoupled one-body propagators [66–73]. In fermionic systems, global antiunitary symmetries and algebraic positivity structures protect weight positivity across broad families of correlated and frustrated models [74–91], alongside contour and basis-rotation mitigation strategies [92–95]. Extending symmetry-protected auxiliary-field QMC to finite-temperature bosons establishes a global route around geometrical frustration [96, 97], yet grand-canonical bosonic traces diverge unless the chemical potential lies strictly below the lowest single-particle band edge and incur cubic matrix-inversion scaling per imaginary-time sweep [96, 98–100]. Ground-state projector QMC at fixed particle number offers a natural alternative free of chemical-potential restrictions because finite-$N_b$ overlaps are polynomials of single-particle amplitudes [101–106]. However, generic many-boson overlaps evaluate to matrix permanents whose exact computation scales exponentially [107], and no general symmetry principle has guaranteed weight positivity for bosonic projector simulations.

In this Letter, we establish a sign-problem-free bosonic projector QMC (BPQMC) framework built on product trial condensates. Because a single-orbital condensate state remains closed under one-body Gaussian propagation, configuration overlaps, Green's functions, and local Metropolis updates reduce to $N$-component vector operations with $O(N_{\tau} N^{2})$ sweep complexity, eliminating matrix inversions entirely. We prove that antiunitary time-reversal symmetry (TRS) with $\Theta^{2}=+I$ ensures non-negative weights for single-orbital trial states at even boson number and for general two-orbital bosonic permanents at any particle number, exposing a fundamental algebraic contrast with fermionic Kramers determinants. Applying BPQMC to frustrated two-flavor Bose-Hubbard models on triangular and kagome lattices, we discover compressible self-bound superfluid droplets obeying universal $N_{\mathrm{tot}}^{1/6}$ Bogoliubov size scaling [11, 108–113] and flat-band hexagonal collapse [114, 115] competing with charge-$4e$-like pair superfluidity [116–120].

---

## Fixed-Number Vector Projection

Projector QMC extracts the ground-state expectation value of an observable $\hat O$ from $\langle \hat O \rangle = \lim_{\theta\to\infty} \langle \Phi_T | e^{-\theta\hat H}\hat O e^{-\theta\hat H} | \Phi_T \rangle / \langle \Phi_T | e^{-2\theta\hat H} | \Phi_T \rangle$, provided the trial state $|\Phi_T\rangle$ retains nonzero overlap with the ground state in the fixed particle-number sector. Consider an interacting bosonic Hamiltonian $\hat H = \hat H_0 + \sum_\gamma g_\gamma \hat O_\gamma^2$ with quadratic part $\hat H_0$ and Hermitian one-body operators $\hat O_\gamma$. Discretizing the projection length $2\theta = N_\tau \Delta\tau$ into $N_\tau$ imaginary-time slices and decoupling each quartic channel via a real Gaussian HS integral [66, 67], $e^{-\Delta\tau g_\gamma \hat O_\gamma^2} = \int (2\pi)^{-1/2}\mathrm{d}\phi\, e^{-\phi^2/2 + \alpha_\gamma \phi \hat O_\gamma}$ with $\alpha_\gamma = \mathrm{i}\sqrt{2\Delta\tau g_\gamma}$ for repulsive $g_\gamma > 0$ and $\alpha_\gamma = \sqrt{-2\Delta\tau g_\gamma}$ for attractive $g_\gamma < 0$, expresses the partition overlap as an integral $\int \mathcal{D}\phi\, P_{\mathrm{HS}}(\phi) \langle \Phi_T | \hat U(2\theta,0) | \Phi_T \rangle$ over Gaussian prior $P_{\mathrm{HS}}(\phi) = \prod_\ell (2\pi)^{-1/2} e^{-\phi_\ell^2/2}$ and one-body propagators $\hat U(\tau_2,\tau_1)$.

For $N$ bosonic modes $\hat{\boldsymbol{a}}^\dagger = (\hat a_1^\dagger, \ldots, \hat a_N^\dagger)$ occupying a single normalized orbital $P \in \mathbb{C}^{N}$, define the $N_b$-boson trial condensate $|\Phi_T^{(1)}(P)\rangle = (N_b!)^{-1/2} (\hat{\boldsymbol{a}}^\dagger P)^{N_b} |0\rangle$. Commuting each creation factor through a one-body Gaussian operator reveals the exact algebraic closure $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle = |\Phi_T^{(1)}(e^{-T}P)\rangle$, while two such states with orbitals $P_L$ and $P_R$ have overlap $(P_L^\dagger P_R)^{N_b}$ [121]. Writing the slice-propagated single-particle matrix as $\mathcal{B}(\tau_2,\tau_1) = \prod_\ell e^{-h_\ell(\phi_\ell)}$ and propagating vectors $P_R(\tau) = \mathcal{B}(\tau,0)P$ and $P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau)$, the full many-body configuration overlap collapses to a single inner product:

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \left[ P^\dagger \mathcal{B}(2\theta,0) P \right]^{N_b}. \tag{1}
$$

Source differentiation of Eq. (1) yields a pure outer-product equal-time Green's function $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi$ at fixed field configuration $\phi$:

$$
\overline{G}_{ij}(\tau) = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)}. \tag{2}
$$

Shifting a local onsite diagonal entry by $\Delta_i = e^{-(h_i'-h_i)}-1$ multiplies the single-particle overlap by $r_b = 1 + \Delta_i \overline{G}_{ii}(\tau)/N_b$, giving configuration weight ratio $r_b^{N_b}$ in $O(1)$ scalar arithmetic per onsite proposal and $O(N^2)$ (or $O(N)$ for sparse lattice hopping) matrix-vector multiplication per slice, yielding $O(N_\tau N^2)$ sweep complexity without matrix inversions. Periodic $L_2$ rescaling of $P_R(\tau)$ and $P_L^\dagger(\tau)$ cancels identically in Eq. (2) and eliminates numerical overflow, while normal-ordered $n$-body observables follow from Eq. (2) with exact factorial prefactors [121].

For two bosonic flavors $\hat{\boldsymbol{a}}$ and $\hat{\boldsymbol{b}}$ with equal particle numbers $N_a = N_b$, pairing conjugate orbitals gives the factorized trial state

$$
|\Phi_T^{(2)}(P)\rangle
    = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b}
      \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle. \tag{3}
$$

Whenever the decoupled single-particle propagators satisfy $\mathcal{B}_b = \mathcal{B}_a^*$, the overlap reduces directly to $W(\phi) = P_{\mathrm{HS}}(\phi) |P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \ge 0$, with each local field update governed by $|r_b|^{2N_b}$.

---

## Time-Reversal Symmetry Criterion

More generally, consider $N_{\mathrm{m}}$ bosonic modes $\hat{\boldsymbol{\psi}}^\dagger$ evolving under arbitrary $\Theta$-invariant one-body slice matrices $h_\ell(\phi_\ell)$ that may couple multiple orbitals or flavors. Here $\Theta = U \mathcal{K}$ is an antiunitary time-reversal operator on the single-particle space, with unitary $U$ and complex conjugation $\mathcal{K}$; the class $\Theta^2 = U U^* = +I$ enforces symmetric $U^{\mathsf{T}} = U$.

> **Theorem 1 (Sign-problem-free criterion).** *Suppose every HS-decoupled slice matrix $h_\ell(\phi_\ell)$ preserves an antiunitary time-reversal symmetry $\Theta = U\mathcal{K}$ with $\Theta^2 = +I$. Then both a single-orbital trial state $|\Phi_T^{(1)}(P)\rangle$ satisfying $P = \Theta P$ at even boson number $N_b$ and a two-orbital state $|\Phi_T^{(2)}(P, \Theta P)\rangle \propto (\hat{\boldsymbol{\psi}}^\dagger P)^{N_b} (\hat{\boldsymbol{\psi}}^\dagger \Theta P)^{N_b} |0\rangle$ at any $N_b \ge 1$ yield real, non-negative weights $W(\phi) \ge 0$.*

Shared symmetry imposes $U^{-1}\mathcal{B}^* U = \mathcal{B}$ on the full single-particle propagator $\mathcal{B} = \mathcal{B}(2\theta,0)$. In the single-orbital case with $P = U P^*$ and $U^{\mathsf{T}} = U$, $(P^\dagger \mathcal{B} P)^* = P^{\mathsf{T}} \mathcal{B}^* P^* = P^\dagger U \mathcal{B}^* U^\dagger P = P^\dagger \mathcal{B} P \in \mathbb{R}$, so an even power $N_b$ guarantees $[P^\dagger \mathcal{B} P]^{N_b} \ge 0$. For the two-orbital state $|\Phi_T^{(2)}\rangle \equiv |\Phi_T^{(2)}(P,\Theta P)\rangle$, defining $\alpha = P^\dagger \mathcal{B} P$ and $\beta = P^\dagger \mathcal{B}(\Theta P)$, the symmetry $\Theta^2 = +I$ enforces $(\Theta P)^\dagger \mathcal{B}(\Theta P) = \alpha^*$ and $(\Theta P)^\dagger \mathcal{B} P = \beta^*$. Summing all $(2N_b)!$ bosonic Fock contractions over the number $k$ of cross-orbital pairings evaluates the resulting $2N_b \times 2N_b$ matrix permanent explicitly to a sum of squares [121]:

$$
\langle \Phi_T^{(2)} | \hat U(2\theta,0) | \Phi_T^{(2)} \rangle
    \propto \sum_{k=0}^{N_b} \binom{N_b}{k}^2 |\alpha|^{2(N_b-k)} |\beta|^{2k} \ge 0. \tag{4}
$$

When cross-flavor hopping vanishes and $\Theta$ swaps two flavors ($U=\sigma_x$) with $P$ supported on the first flavor, $\beta = 0$ and Eq. (4) reduces directly to the factorized weight of Eq. (3) (complete derivations and contrasting symmetry classes relative to fermionic determinants [75, 80, 82] appear in SM Sec. III [121]).

---

## Frustrated Two-Flavor Bose-Hubbard Model

To investigate ground-state phases of strongly interacting frustrated bosons on isotropic two-dimensional lattices, we consider the two-flavor Bose-Hubbard Hamiltonian

$$
\begin{aligned}
    \hat H ={}& t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) \\
    &+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
    + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2,
\end{aligned} \tag{5}
$$

with frustrated nearest-neighbor hopping $t > 0$, number operators $\hat n_{a,i} = \hat a_i^\dagger \hat a_i$ and $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$, balanced flavor populations $N_a = N_b$, and total filling $n = N_{\mathrm{tot}}/N$ ($N_{\mathrm{tot}} = 2N_b$). Here $U_1 \ge 0$ penalizes local flavor imbalance, whereas $U_2 \le 0$ introduces an attractive total-density interaction. Applying the HS transformation decouples $U_1$ into opposite imaginary onsite potentials $\pm \mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}\hat n_{a/b,i}$ and $U_2$ into a shared real potential $\sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}(\hat n_{a,i}+\hat n_{b,i})$. Both channels preserve the flavor-exchange TRS $\Theta = \sigma_x \mathcal{K}$ ($\Theta^2 = +I$), guaranteeing strictly non-negative weights across the entire $(U_1 \ge 0, U_2 \le 0, n)$ parameter space by Theorem 1. Quantitative benchmarks against fixed-sector exact diagonalization (ED) on triangular and kagome clusters across both $U_1 > 0$ and $U_2 < 0$ agree within statistical uncertainties (SM Fig. S1 [121]).

To diagnose spatial localization, superfluidity, and pair condensation, we measure the inverse participation ratio $\mathrm{IPR} = N_b^{-2}\sum_i \langle \hat n_{a,i}^2 \rangle$ (with effective extent $\xi = \mathrm{IPR}^{-1/2}$, internal density $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$, and shot-noise-subtracted estimator $\overline{\mathrm{IPR}}$ [121]), single-particle and pair superfluid structure factors $S_{\mathrm{SF}}(\boldsymbol{k})$ and $S_{\mathrm{PSF}}(\boldsymbol{k}) = N^{-2}\sum_{ij} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle$, and correlation-length ratios $R_{\mathcal{O}}(\boldsymbol{k}) = 1 - S_{\mathcal{O}}(\boldsymbol{k}+\delta\boldsymbol{k})/S_{\mathcal{O}}(\boldsymbol{k})$.

> **FIG. 1. Triangular-lattice phase diagram and compressible droplet scaling ($t=1$).** (a) $U_1$–$n$ phase diagram at $U_2=0$ ($L=36$, $2\theta=32$, $\Delta\tau=0.01$) colored by $R_{\mathrm{SF}}(\boldsymbol{K})$, separating the Uniform SF from the self-bound Superfluid Droplet regime. (b) $U_1$–$U_2$ phase diagram at $n=2$ ($L=36$) on the shared $R_{\mathrm{SF}}(\boldsymbol{K})$ scale. (c) Real-space 2D density correlation $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}} \rangle/n^2$ ($L=36$, $n=32$, $U_1=5$) showing a localized self-bound droplet surrounded by vacuum. (d) Radial superfluid correlation $C_{\mathrm{SF}}(r)/C_{\mathrm{SF}}(0)$ along the $\cos(\boldsymbol{K}\cdot\boldsymbol{r})=+1$ sublattice at $L=36$, contrasting Uniform SF ($U_1=0.05, n=1$) with exponential droplet localization ($U_1=5, n=32$). (e) Universal collapse of rescaled droplet diameter $\xi (U_1/t)^{1/6}$ versus $N_{\mathrm{tot}}$ across $L \in \{18,\ldots,60\}$ and $U_1 \in \{5,10,50,100\}$, tracking the Bogoliubov prediction $N_{\mathrm{tot}}^{1/6}$ (dashed line).

---

## Triangular-Lattice Droplet Scaling

On the triangular lattice ($N = L^2$) with frustrated hopping $t > 0$, the single-particle dispersion has degenerate minima at the Brillouin-zone corners $\pm\boldsymbol{K}$ ($\varepsilon_{\min} = -3t$). Mapping lattices up to $60\times 60$ sites ($t=1$) reveals two ground-state regimes at $U_2 = 0$ [Fig. 1(a)]: a Uniform SF at weak $U_1$ and a spatially self-bound Superfluid Droplet at strong $U_1$. Throughout the Uniform SF regime, $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$ and $C_{\mathrm{SF}}(r)$ persists across the system [Fig. 1(d)], accompanied by a weak $2\boldsymbol{K} = \boldsymbol{K}'$ density harmonic induced by condensate interference [121].

Above a finite-size crossover $U_{1,c}(L,n)$, bosons self-bind into a localized superfluid droplet of diameter $\xi \ll L$ surrounded by vacuum [Fig. 1(c),(d)]. While global coherence vanishes ($R_{\mathrm{SF}}(\boldsymbol{K}) \to 0$), bosons remain locally superfluid inside the droplet core. Remarkably, whereas continuum quantum droplets stabilized by Lee-Huang-Yang repulsion lock at an incompressible saturation density [11, 108–113, 122–128], both $\xi$ and the internal density $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$ are independent of ambient lattice size $L$ and obey universal power laws in $N_{\mathrm{tot}}$ and $U_1$.

This compressible scaling originates from zero-point fluctuations of the relative-density mode inside the droplet core. Expanding $U_1 \sum_i (\hat n_{a,i}-\hat n_{b,i})^2$ in relative Bogoliubov modes $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}}-\hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ around internal density $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$ ($U_1 n_{\mathrm{eff}} \gg t$) yields the gapped spectrum $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$, where $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}}-\varepsilon_{\boldsymbol{K}} \ge 0$ [121]. Zero-point fluctuations cancel the bare interaction cost $U_1 N_{\mathrm{tot}}$ through local flavor-number locking and leave a positive confining fluctuation energy $\sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi \sqrt{t U_1 N_{\mathrm{tot}}}$. Balancing this linear confinement energy against the kinetic envelope localization energy $\sim t N_{\mathrm{tot}}/\xi^2$ yields

$$
\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
    \mathrm{IPR} \sim N_{\mathrm{tot}}^{-1/3}, \qquad
    n_{\mathrm{eff}} \sim N_{\mathrm{tot}}^{2/3}. \tag{6}
$$

Substituting $\xi$ into the droplet energy gives an excess cost $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$ above $-3t N_{\mathrm{tot}}$, which undercuts the weak-coupling Uniform SF energy $E_{\mathrm{SF}} \sim U_1 N_{\mathrm{tot}}$ once $U_1/t \gtrsim \max(N_{\mathrm{tot}}^{-1/2}, N_{\mathrm{tot}}/L^6)$ on a finite $L\times L$ lattice ($\xi \ll L$). At fixed density $n$, this crossover scale decreases as $L^{-1}$, matching the downward finite-size shift of $R_{\mathrm{SF}}(\boldsymbol{K})$ observed up to $L=42$ (SM Fig. S2 [121]). Fitting $\xi \propto N_{\mathrm{tot}}^\alpha U_1^{-\beta}$ to converged droplet simulations across $L \in \{18,\ldots,60\}$ and $N_{\mathrm{tot}} \in [10^3,10^5]$ gives $\alpha = 0.169(2)$ ($\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.338(5)}$) at $U_1 = 50$ ($\Delta\tau = 0.001$) and a joint multi-$U_1$ fit $\alpha = 0.178(4)$ and $\beta = 0.158(4)$ across $U_1 \in \{5,10,50,100\}$ [Fig. 1(e)], closely tracking the analytical $1/6$ exponents. Introducing attractive $U_2 < 0$ compresses droplets further into Single-Site Collapse and shrinks the Uniform SF regime [Fig. 1(b) and SM Fig. S2(d)].

> **FIG. 2. Kagome-lattice phase diagrams and pair superfluidity ($t=1$).** (a) $U_1$–$n$ phase diagram at $U_2=0$ ($L=12$, $2\theta=1024$, $\Delta\tau=0.1$) colored by $\mathrm{IPR}$, separating Pair Superfluid (PSF) from Hexagonal Collapse ($\mathrm{IPR} \approx 1/6$); hatching ($n \ge 10^3, U_1 \ge 10$) marks local-update sampling stiffness. (b) $U_1$–$U_2$ diagram at $n=2$ ($L=12$) on the same $\mathrm{IPR}$ scale, showing PSF, Hexagonal Collapse, and Single-Site Collapse ($\mathrm{IPR} \approx 1$). (c),(d) Real-space 2D pair correlation $C_{\mathrm{PSF}}(\boldsymbol{r})/n^2$ and single-particle correlation $|C_{\mathrm{SF}}(\boldsymbol{r})|/n$ inside the PSF ($L=36$, $n=2$, $U_1=0.005$) on a shared color scale. (e) Finite-size scaling of $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ at $n=2$ for $L=6\text{--}36$; the inset confirms persistent PSF order up to $L=48$ at high $n$ and moderate $U_1$.

> **FIG. 3. Flat-band hexagonal collapse mechanism and correlation profiles ($t=1$).** (a) Compact localized eigenstate $|\psi_{\mathrm{hex}}\rangle$ at the flat-band energy $\varepsilon_{\mathrm{flat}} = -2t$: alternating signs $(+,-,+,-,+,-)$ around one hexagon cancel hopping identically onto all exterior sites. (b) Real-space 2D density correlation $\langle \hat n_{a,0}\hat n_{a,\boldsymbol{r}}\rangle$ in Hexagonal Collapse ($L=12$, $n=2$, $U_1=10$), illuminating the two six-site hexagons sharing $\boldsymbol{r}=0$. (c) Linear-scale radial correlation profiles comparing $L=48$ PSF ($n=20$, $U_1=0.001$: long-range $C_{\mathrm{PSF}}/n^2 \approx 0.30$ alongside vanishing $C_{\mathrm{SF}}/n \approx 0$) with $L=12$ Hexagonal Collapse ($U_1=10$: decay to zero beyond the hexagon).

---

## Kagome Flat-Band Collapse and Pair Superfluidity

On the kagome lattice ($N = 3L^2$ sites) with frustrated hopping $t > 0$, the lowest single-particle band is strictly dispersionless at $\varepsilon_{\min} = -2t$ [114]. Because macroscopic kinetic degeneracy frustrates single-boson condensation, weak repulsive $U_1$ stabilizes a $\boldsymbol{\Gamma}$-point Pair Superfluid (PSF) [116, 117, 129–135], in which single-particle coherence decays to zero away from $\boldsymbol{r}=0$ while bound flavor pairs maintain true long-range order ($R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$) [Fig. 2(a),(c)–(e) and Fig. 3(c)]. This bosonic PSF provides a direct counterpart to fermionic charge-$4e$ superconductivity [118–120, 136–140], where quartic pair condensation survives without quadratic single-particle coherence.

Increasing $U_1$ at $U_2 = 0$ drives a transition from uniform PSF into Hexagonal Collapse, concentrating all $N_{\mathrm{tot}}$ bosons onto the six perimeter sites of a single hexagon with $\mathrm{IPR} \approx 1/6$ [Fig. 2(a) and Fig. 3(b),(c)]. This macroscopic state directly realizes a compact localized eigenstate (CLS) of the kagome flat band [114, 115]: alternating amplitudes $(+,-,+,-,+,-)$ around one hexagon cancel hopping amplitudes identically on all adjacent exterior triangles [Fig. 3(a)], pinning the kinetic energy at the exact band minimum $-2t N_{\mathrm{tot}}$ while localizing density to optimize relative-number fluctuations. At very small particle numbers ($N_b \lesssim 27\text{--}36$ at $U_1 = 20$), a tighter finite-$N$ cluster appears and disappears as $L$ and $N_{\mathrm{tot}}$ grow, whereas at moderate $U_1 \le 1$ uniform PSF extends deep into high filling up to $n = 2\times 10^4$ and $L=48$ [Fig. 2(e) inset and SM Fig. S3 [121]]. The hatched region ($n \ge 10^3, U_1 \ge 10$) in Fig. 2(a) denotes autocorrelation stiffness under fixed-step local updates. Finally, turning on $U_2 < 0$ breaks the flat-band energy balance once $|U_2| N_{\mathrm{tot}}$ overcomes the kinetic scale, driving a sharp transition from Hexagonal Collapse to Single-Site Collapse ($\mathrm{IPR} \approx 1$) [Fig. 2(b)].

---

## Concluding Remarks

We have established a sign-problem-free bosonic projector QMC framework uniting fixed-particle-number projection with algebraic closure of product trial condensates. Eliminating chemical-potential bounds and reducing sweep complexity to $O(N_\tau N^2)$ opens unbiased ground-state simulations of frustrated bosons up to thousands of lattice sites and millions of particles. Proving that antiunitary time-reversal symmetry with $\Theta^2 = +I$ protects weight positivity for both even-$N_b$ single-orbital condensates and general two-orbital bosonic permanents clarifies the symmetry distinction between bosonic permanents and fermionic determinants. On frustrated triangular and kagome lattices, BPQMC reveals compressible critical superfluid droplets and flat-band hexagonal collapse competing with pair superfluidity. Developing global or hybrid updates at extreme densities and exploring $\Theta^2=+I$ cross-flavor coupled models present promising directions for future work.

---

## Acknowledgments

We thank Lei Wang for helpful discussions. Y.-K.Y. and Z.-X.L. are supported by the National Natural Science Foundation of China under Grant Nos. 12347107 and 12474146, and Beijing Natural Science Foundation under Grant No. JR25007. Z.-X.L. is supported by the New Cornerstone Investigator Program. The core ideas of this work were conceived by the authors, who used Anthropic's Claude 4 series (Claude Opus 4.1), OpenAI's GPT-5 through GPT-6.1 models (including GPT-5-Codex, GPT-5.1-Codex-Max, GPT-5.4, and GPT-6.1 Sol), and Google's Gemini Neon model to assist with discussions, mathematical derivations, code development, and manuscript preparation. The authors understand and have independently verified all derivations, codes, numerical results, and text, and take full responsibility for the entire work.

---

## Data availability

The curated phase-diagram datasets, exact-diagonalization checks, and plotting scripts are available in the BPQMC-paper repository and Ref. [141].

---

## Code availability

The BPQMC Fortran/MPI solver is available under the MIT license in Ref. [141].
