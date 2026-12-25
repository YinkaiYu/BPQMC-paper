# Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`main.tex`](../main.tex). Highlight any sentence or formula to leave inline comments; canonical edits are applied to `main.tex`, compiled to `pdf/main.pdf`, and refreshed via `scripts/sync-review.py` (see [`review/README.md`](README.md)).*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Baseline:** `review-r1` (`d6cade6`) — Clean baseline — zero diff highlights.

---

## Review Map

- Abstract
- Introduction
- Bosonic Projector Quantum Monte Carlo
- Sign-Problem-Free Criterion
- Frustrated Two-Flavor Bose-Hubbard Model
- Triangular-Lattice Superfluid Droplets
- Kagome Pair Superfluidity and Hexagonal Collapse
- Concluding Remarks
- Acknowledgments
- Data availability
- Code availability

---

## Abstract

The sign problem stands as a fundamental barrier to numerically exact quantum Monte Carlo simulations of strongly interacting quantum matter, with geometrical frustration making zero-temperature bosonic phases especially elusive. Here we establish a sign-problem-free bosonic projector quantum Monte Carlo framework that accesses ground states directly at fixed particle number. By propagating product trial condensates that remain closed under one-body imaginary-time evolution, many-boson overlaps, equal-time observables, and local updates reduce to single-particle vector operations, avoiding matrix inversions and chemical-potential restrictions while achieving quadratic scaling in lattice size. We prove that time-reversal symmetry guarantees strictly non-negative configuration weights even on frustrated lattices. Applying this framework to frustrated two-flavor Bose-Hubbard models, we map the ground-state phase diagrams on triangular and kagome lattices, uncovering compressible self-bound superfluid droplets with universal power-law size scaling alongside flat-band hexagonal collapse competing with pair superfluidity. Our work opens a scalable, unbiased route to strongly correlated frustrated bosonic matter.

---

## Introduction

Understanding strongly interacting quantum many-body systems remains a central challenge across modern physics, and geometrically frustrated bosons host an extraordinary diversity of zero-temperature phases, including supersolids, self-bound quantum droplets, chiral superfluids, fractional quantum Hall liquids, and quantum spin liquids [1–16]. Advances in ultracold atoms, dipolar gases, and Rydberg arrays now realize these frustrated Bose-Hubbard models directly with single-site control [17–32]. Yet determining unbiased ground states on large two-dimensional lattices remains a formidable barrier. Tensor-network and variational wave-function methods provide sharp insights on quasi-one-dimensional cylinders and variational manifolds [33–44], whereas scalable world-line and stochastic-series-expansion quantum Monte Carlo (QMC) algorithms [45–51] assemble statistical weights from local Hamiltonian matrix elements. Whenever hopping amplitudes frustrate closed loops, destructive interference produces negative weights and an exponential sign problem [52–60], confining sign-free local-basis simulations to specialized dimer and spin geometries [61–65].

Auxiliary-field QMC transcends this local construction by decoupling interactions through a Hubbard-Stratonovich (HS) transformation and evaluating quantum weights globally at fixed auxiliary fields [66–73]. In fermionic systems, global antiunitary symmetries and algebraic positivity structures protect weight positivity across broad families of correlated models [74–91], complemented by contour and basis-rotation strategies [92–95]. Extending this global symmetry principle to finite-temperature bosons has recently opened a sign-problem-free auxiliary-field route past geometrical frustration [96, 97]. Reaching zero-temperature ground states directly at arbitrary controlled boson density calls for a canonical projector framework [98–103], where fixing particle number naturally removes grand-canonical chemical-potential constraints [104–106]. Two fundamental barriers have long blocked this route. Generic many-boson overlaps evaluate to matrix permanents whose exact computation scales exponentially [107], and no general symmetry principle has guaranteed weight positivity in bosonic projector simulations.

In this Letter, we resolve both barriers by establishing a sign-problem-free bosonic projector QMC (BPQMC) framework built on product trial condensates. Because a single-orbital bosonic condensate remains closed under one-body Gaussian propagation, configuration overlaps, equal-time correlations, and local updates reduce to single-particle vector operations with quadratic scaling in lattice size, avoiding matrix inversions altogether. We prove that antiunitary time-reversal symmetry (TRS) guarantees strictly non-negative configuration weights both for single-orbital trial states at even boson number and for general two-orbital bosonic permanents at arbitrary particle number, revealing a sharp algebraic contrast with fermionic Kramers determinants. Applying BPQMC to frustrated two-flavor Bose-Hubbard models on large triangular and kagome lattices, we uncover compressible self-bound superfluid droplets obeying universal power-law Bogoliubov size scaling [11, 108–113] and flat-band hexagonal collapse [114, 115] competing with charge-$4e$-like pair superfluidity [116–120].

---

## Bosonic Projector Quantum Monte Carlo

Projector QMC isolates the ground state of an interacting bosonic Hamiltonian $\hat H$ by evolving a fixed-particle-number trial state $|\Phi_T\rangle$ over imaginary time $2\theta$. Whenever $|\Phi_T\rangle$ has nonzero overlap with the ground state, observables converge to their exact ground-state values as $\theta \to \infty$. Writing the Hamiltonian as a quadratic part plus squared Hermitian one-body interaction channels, discretizing $2\theta = N_\tau \Delta\tau$ into $N_\tau$ slices, and applying a real Gaussian HS transformation [66, 67] expresses the partition overlap $\langle \Phi_T | e^{-2\theta \hat H} | \Phi_T \rangle$ as an integral over auxiliary fields $\phi$ weighted by a Gaussian prior $P_{\mathrm{HS}}(\phi)$ and a slice-ordered one-body propagator $\hat U(2\theta,0)$ (SM Sec. I [121]).

The decisive simplification overcoming exponential permanent complexity is choosing a trial condensate in which all $N_b$ bosons occupy one normalized single-particle orbital $P$ across $N$ lattice sites, $|\Phi_T^{(1)}(P)\rangle \propto (\hat{\boldsymbol{a}}^\dagger P)^{N_b} |0\rangle$. Commuting each creation factor through a one-body Gaussian operator maps any single-orbital condensate directly onto another single-orbital condensate [121]. Iterating this algebraic closure across all slices governed by the single-particle propagation matrix $\mathcal{B}(2\theta,0)$ collapses the entire many-boson configuration overlap onto a single scalar inner product raised to the power $N_b$:

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \left[ P^\dagger \mathcal{B}(2\theta,0) P \right]^{N_b}. \tag{1}
$$

This vector closure transforms every stage of the Monte Carlo simulation. Source differentiation of Eq. (1) shows that, at any imaginary-time slice, the equal-time Green's function factorizes into an outer product of the forward- and backward-propagated single-particle vectors $P_R(\tau)$ and $P_L(\tau)$ [121]. Proposing an onsite field update therefore evaluates the exact weight ratio in $O(1)$ scalar arithmetic without matrix inversions, and advancing the trial vectors across all $N_\tau$ slices requires only matrix-vector products at $O(N_\tau N^2)$ total sweep cost (or $O(N_\tau N)$ for sparse lattice hopping). Periodic norm rescaling of $P_R(\tau)$ and $P_L(\tau)$ cancels identically in all ratios and observables, preventing floating-point overflow even for millions of bosons. Complete derivations of the fast updates, stabilization, and exact normal-ordered $n$-body estimators are given in SM Sec. II [121].

For two bosonic flavors $\hat{\boldsymbol{a}}$ and $\hat{\boldsymbol{b}}$ with equal populations $N_a = N_b$, pairing conjugate orbitals defines the factorized trial state

$$
|\Phi_T^{(2)}(P)\rangle
    = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b}
      \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle. \tag{2}
$$

Whenever the decoupled single-particle propagators form a complex-conjugate pair, $\mathcal{B}_b = \mathcal{B}_a^*$, the configuration overlap evaluates directly to the non-negative modulus squared $|P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \ge 0$, preserving the exact same $O(N_\tau N^2)$ vector-update complexity.

---

## Sign-Problem-Free Criterion

More generally, consider multi-orbital or multi-flavor bosonic systems with creation operators $\hat{\boldsymbol{\psi}}^\dagger$ evolving under arbitrary HS-decoupled one-body propagators that may include cross-flavor couplings. An antiunitary time-reversal operator $\Theta = U\mathcal{K}$ (with unitary $U$ and complex conjugation $\mathcal{K}$) satisfying $\Theta^2 = +I$ imposes symmetric $U^{\mathsf{T}} = U$ and provides a general positivity principle for bosonic projector QMC.

> **Theorem 1 (Sign-problem-free criterion).** *Suppose every HS-decoupled one-body slice preserves an antiunitary time-reversal symmetry $\Theta$ with $\Theta^2 = +I$. Then both a $\Theta$-invariant single-orbital trial state $|\Phi_T^{(1)}(P)\rangle$ ($P = \Theta P$) at even boson number $N_b$ and a paired two-orbital trial state $|\Phi_T^{(2)}(P, \Theta P)\rangle \propto (\hat{\boldsymbol{\psi}}^\dagger P)^{N_b} (\hat{\boldsymbol{\psi}}^\dagger \Theta P)^{N_b} |0\rangle$ at any $N_b \ge 1$ yield real, non-negative configuration weights.*

Shared symmetry imposes $U \mathcal{B}^* U^\dagger = \mathcal{B}$ on the full single-particle propagator $\mathcal{B} = \mathcal{B}(2\theta,0)$. In the single-orbital case with $P = \Theta P$ and $U^{\mathsf{T}} = U$, conjugating the overlap maps $P^\dagger \mathcal{B} P$ directly onto itself, forcing it to be real so that any even power $N_b$ is non-negative. In the two-orbital case $|\Phi_T^{(2)}\rangle \equiv |\Phi_T^{(2)}(P, \Theta P)\rangle$, defining the intra- and cross-orbital single-particle amplitudes $\alpha = P^\dagger \mathcal{B} P$ and $\beta = P^\dagger \mathcal{B}(\Theta P)$, the symmetry $\Theta^2 = +I$ locks the conjugate amplitudes to $(\Theta P)^\dagger \mathcal{B}(\Theta P) = \alpha^*$ and $(\Theta P)^\dagger \mathcal{B} P = \beta^*$. Grouping all bosonic contractions by the number $k$ of cross-orbital pairings evaluates the resulting $2N_b \times 2N_b$ matrix permanent explicitly as a sum of squares [121]:

$$
\langle \Phi_T^{(2)} | \hat U(2\theta,0) | \Phi_T^{(2)} \rangle
    \propto \sum_{k=0}^{N_b} \binom{N_b}{k}^2 |\alpha|^{2(N_b-k)} |\beta|^{2k} \ge 0. \tag{3}
$$

When cross-flavor hopping vanishes and $\Theta$ swaps two flavors ($U = \sigma_x$), $\beta = 0$ and Eq. (3) reduces directly to the factorized weight of Eq. (2). Notably, whereas fermionic auxiliary-field determinants rely on Kramers pairing under $\Theta^2 = -I$ [75, 80, 82], bosonic permanents require $\Theta^2 = +I$ so that cross-orbital contractions add constructively (complete proof and symmetry comparison in SM Sec. III [121]).

---

## Frustrated Two-Flavor Bose-Hubbard Model

To explore strongly interacting frustrated bosons on large isotropic two-dimensional lattices, we investigate the two-flavor Bose-Hubbard Hamiltonian

$$
\begin{aligned}
    \hat H ={}& t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) \\
    &+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
    + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2,
\end{aligned} \tag{4}
$$

with frustrated nearest-neighbor hopping $t > 0$, balanced flavor populations $N_a = N_b$, and total filling $n = N_{\mathrm{tot}}/N$ ($N_{\mathrm{tot}} = 2N_b$). Here $U_1 \ge 0$ penalizes local flavor imbalance and decouples into opposite imaginary onsite potentials on flavors $a$ and $b$, whereas $U_2 \le 0$ mediates total-density attraction and decouples into a shared real onsite potential. Both channels preserve the flavor-exchange TRS $\Theta = \sigma_x \mathcal{K}$ ($\Theta^2 = +I$), guaranteeing strictly non-negative weights across the entire $(U_1 \ge 0, U_2 \le 0)$ phase diagram at arbitrary filling by Theorem 1. Benchmarks against fixed-sector exact diagonalization (ED) on triangular and kagome clusters confirm quantitative agreement within statistical errors across both interaction channels (SM Fig. S1 [121]).

To diagnose spatial localization, single-particle coherence, and pair condensation, we measure the inverse participation ratio $\mathrm{IPR}$ (defining the effective extent $\xi = \mathrm{IPR}^{-1/2}$ and internal density $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$), the real-space single-particle and pair correlations $C_{\mathrm{SF}}(\boldsymbol{r})$ and $C_{\mathrm{PSF}}(\boldsymbol{r})$, and the dimensionless correlation-length ratios $R_{\mathrm{SF}}(\boldsymbol{k})$ and $R_{\mathrm{PSF}}(\boldsymbol{k})$ (explicit operator definitions appear in SM Sec. IV [121]).

> **FIG. 1. Triangular-lattice phase diagram and compressible droplet scaling ($t=1$).** (a) $U_1$–$n$ phase diagram at $U_2=0$ ($L=36$, $2\theta=32$, $\Delta\tau=0.01$) colored by $R_{\mathrm{SF}}(\boldsymbol{K})$, separating the Uniform SF from the self-bound Superfluid Droplet regime. (b) $U_1$–$U_2$ phase diagram at $n=2$ ($L=36$) on the shared $R_{\mathrm{SF}}(\boldsymbol{K})$ scale. (c) Real-space 2D density correlation $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}} \rangle/n^2$ ($L=36$, $n=32$, $U_1=5$) showing a localized self-bound droplet surrounded by vacuum. (d) Radial superfluid correlation $C_{\mathrm{SF}}(r)/C_{\mathrm{SF}}(0)$ along the $\cos(\boldsymbol{K}\cdot\boldsymbol{r})=+1$ sublattice at $L=36$, contrasting Uniform SF ($U_1=0.05, n=1$) with exponential droplet localization ($U_1=5, n=32$). (e) Universal collapse of rescaled droplet diameter $\xi (U_1/t)^{1/6}$ versus $N_{\mathrm{tot}}$ across $L \in \{18,\ldots,60\}$ and $U_1 \in \{5,10,50,100\}$, tracking the Bogoliubov prediction $N_{\mathrm{tot}}^{1/6}$ (dashed line).

---

## Triangular-Lattice Superfluid Droplets

On the triangular lattice ($N = L^2$) with frustrated hopping $t > 0$, the single-particle dispersion attains degenerate minima at the Brillouin-zone corners $\pm\boldsymbol{K}$. Large-scale BPQMC simulations up to $60\times 60$ sites ($t = 1$) reveal two distinct ground-state regimes at $U_2 = 0$ [Fig. 1(a)]. At weak $U_1$, bosons form a Uniform SF with long-range single-particle coherence ($R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$) spanning the lattice [Fig. 1(d)], accompanied by a weak density harmonic from condensate interference [121]. Above a finite-size crossover scale, the bosons self-bind into a localized Superfluid Droplet of diameter $\xi \ll L$ surrounded by vacuum [Fig. 1(c),(d)], where global phase coherence vanishes while local superfluidity persists inside the droplet core.

Whereas continuum quantum droplets stabilized by Lee-Huang-Yang repulsion lock at an incompressible saturation density [11, 108–113, 122–128], these lattice droplets remain strongly compressible. Both their diameter $\xi$ and internal density $n_{\mathrm{eff}}$ are independent of ambient lattice size $L$ and follow universal power laws in $N_{\mathrm{tot}}$ and $U_1$.

This power-law scaling originates from zero-point fluctuations of the gapped relative-density mode inside the droplet core. Within strong-coupling Bogoliubov theory (SM Sec. V [121]), zero-point fluctuations lock local flavor populations to cancel the bare interaction energy and leave a positive confining fluctuation cost scaling linearly with droplet diameter as $\xi\sqrt{t U_1 N_{\mathrm{tot}}}$. Minimizing the sum of this confinement energy and the kinetic localization cost $t N_{\mathrm{tot}}/\xi^2$ of the condensate envelope yields

$$
\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
    n_{\mathrm{eff}} \sim \left(\frac{U_1}{t}\right)^{1/3} N_{\mathrm{tot}}^{2/3}. \tag{5}
$$

Converged droplet simulations across $L \in \{18,\ldots,60\}$ and $N_{\mathrm{tot}} \in [10^3, 10^5]$ collapse cleanly onto Eq. (5) [Fig. 1(e) and SM Fig. S2 [121]]. Fitting $\xi \propto N_{\mathrm{tot}}^\alpha U_1^{-\beta}$ gives $\alpha = 0.169(2)$ at $U_1 = 50$, while a joint multi-$U_1$ fit across $U_1 \in \{5,10,50,100\}$ yields $\alpha = 0.178(4)$ and $\beta = 0.158(4)$, closely tracking the analytical $1/6$ exponents. Comparing the resulting subextensive droplet energy against the uniform superfluid further predicts that the crossover scale decreases systematically with $L$ at fixed filling, consistent with finite-size scans up to $L = 42$ (SM Fig. S2 [121]). Introducing attractive $U_2 < 0$ shrinks the Uniform SF regime and compresses droplets further into single-site collapse [Fig. 1(b) and SM Fig. S2(d)].

> **FIG. 2. Kagome-lattice phase diagrams and pair superfluidity ($t=1$).** (a) $U_1$–$n$ phase diagram at $U_2=0$ ($L=12$, $2\theta=1024$, $\Delta\tau=0.1$) colored by $\mathrm{IPR}$, separating Pair Superfluid (PSF) from Hexagonal Collapse ($\mathrm{IPR} \approx 1/6$). Hatching ($n \ge 10^3, U_1 \ge 10$) marks local-update sampling stiffness. (b) $U_1$–$U_2$ diagram at $n=2$ ($L=12$) on the same $\mathrm{IPR}$ scale, showing PSF, Hexagonal Collapse, and Single-Site Collapse ($\mathrm{IPR} \approx 1$). (c),(d) Real-space 2D pair correlation $C_{\mathrm{PSF}}(\boldsymbol{r})/n^2$ and single-particle correlation $|C_{\mathrm{SF}}(\boldsymbol{r})|/n$ inside the PSF ($L=36$, $n=2$, $U_1=0.005$) on a shared color scale. (e) Finite-size scaling of $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ at $n=2$ for $L=6\text{--}36$. The inset confirms persistent PSF order up to $L=48$ at high $n$ and moderate $U_1$.

> **FIG. 3. Flat-band hexagonal collapse mechanism and correlation profiles ($t=1$).** (a) Compact localized eigenstate $|\psi_{\mathrm{hex}}\rangle$ at the flat-band energy $\varepsilon_{\mathrm{flat}} = -2t$. Alternating signs $(+,-,+,-,+,-)$ around one hexagon cancel hopping identically onto all exterior sites. (b) Real-space 2D density correlation $\langle \hat n_{a,0}\hat n_{a,\boldsymbol{r}}\rangle$ in Hexagonal Collapse ($L=12$, $n=2$, $U_1=10$), illuminating the two six-site hexagons sharing $\boldsymbol{r}=0$. (c) Linear-scale radial correlation profiles comparing $L=48$ PSF ($n=20$, $U_1=0.001$, long-range $C_{\mathrm{PSF}}/n^2 \approx 0.30$ alongside vanishing $C_{\mathrm{SF}}/n \approx 0$) with $L=12$ Hexagonal Collapse ($U_1=10$, decaying to zero beyond the hexagon).

---

## Kagome Pair Superfluidity and Hexagonal Collapse

On the kagome lattice ($N = 3L^2$) with frustrated hopping $t > 0$, the lowest single-particle band is strictly flat at energy $-2t$ [114]. Because this macroscopic kinetic degeneracy frustrates single-boson condensation, weak repulsive $U_1$ stabilizes a uniform $\boldsymbol{\Gamma}$-point Pair Superfluid (PSF) [116, 117, 129–135]. As shown directly by real-space correlations up to $L = 48$ [Fig. 2(c)–(e) and Fig. 3(c)], single-particle coherence decays rapidly to zero away from the origin while bound flavor pairs maintain true long-range order ($R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$). This uniform PSF realizes a direct bosonic counterpart to fermionic charge-$4e$ superconductivity [118–120, 136–140], where quartic pair condensation survives without quadratic single-particle coherence.

Increasing $U_1$ at $U_2 = 0$ drives a sharp transition from uniform PSF into Hexagonal Collapse, concentrating all bosons onto the six perimeter sites of a single hexagon with $\mathrm{IPR} \approx 1/6$ [Fig. 2(a) and Fig. 3(b),(c)]. This macroscopic state directly realizes a compact localized eigenstate of the kagome flat band [114, 115]. Alternating amplitudes $(+,-,+,-,+,-)$ around one hexagon cancel hopping identically onto all adjacent exterior triangles [Fig. 3(a)], pinning the kinetic energy at the exact band minimum while localizing density to minimize relative-number fluctuations. At very small boson numbers, a tighter finite-size cluster appears and disappears as $L$ grows, whereas at moderate $U_1$ uniform PSF extends smoothly into high fillings up to $L = 48$ [Fig. 2(e) inset and SM Fig. S3 [121]]. Hatching in Fig. 2(a) marks the strong-coupling, high-density regime where fixed-step local updates encounter sampling stiffness. Finally, adding attractive $U_2 < 0$ breaks the flat-band energy balance and drives Hexagonal Collapse into Single-Site Collapse ($\mathrm{IPR} \approx 1$) [Fig. 2(b)].

---

## Concluding Remarks

We have established a sign-problem-free bosonic projector QMC framework uniting fixed-particle-number ground-state projection with algebraic closure of product trial condensates. Reducing many-boson overlaps and updates to single-particle vector operations removes chemical-potential restrictions and achieves quadratic scaling in lattice size, enabling unbiased ground-state simulations across thousands of frustrated lattice sites and millions of bosons. Proving that antiunitary time-reversal symmetry with $\Theta^2 = +I$ guarantees non-negative configuration weights for both single-orbital condensates and general two-orbital bosonic permanents clarifies the fundamental symmetry contrast between bosonic permanents and fermionic determinants. On frustrated triangular and kagome lattices, this method uncovers compressible self-bound superfluid droplets obeying universal power-law scaling alongside flat-band hexagonal collapse competing with charge-$4e$-like pair superfluidity. Developing global or hybrid updates at extreme densities and exploring cross-flavor $\Theta^2 = +I$ models open rich directions for future studies of strongly correlated bosonic matter.

---

## Acknowledgments

We thank Lei Wang for helpful discussions. Y.-K.Y. and Z.-X.L. are supported by the National Natural Science Foundation of China under Grant Nos. 12347107 and 12474146, and Beijing Natural Science Foundation under Grant No. JR25007. Z.-X.L. is supported by the New Cornerstone Investigator Program. The core ideas of this work were conceived by the authors, who used Anthropic's Claude 4 series (Claude Opus 4.1), OpenAI's GPT-5 through GPT-6.1 models (including GPT-5-Codex, GPT-5.1-Codex-Max, GPT-5.4, and GPT-6.1 Sol), and Google's Gemini Neon model to assist with discussions, mathematical derivations, code development, and manuscript preparation. The authors understand and have independently verified all derivations, codes, numerical results, and text, and take full responsibility for the entire work.

---

## Data availability

The curated phase-diagram datasets, exact-diagonalization checks, and plotting scripts are available in the BPQMC-paper repository and Ref. [141].

---

## Code availability

The BPQMC Fortran/MPI solver is available under the MIT license in Ref. [141].
