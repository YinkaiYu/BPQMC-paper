# Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`main.tex`](../main.tex). Highlight any sentence or formula to leave inline comments; canonical edits are applied to `main.tex`, compiled to `pdf/main.pdf`, and refreshed via `scripts/sync-review.py` (see [`review/README.md`](README.md)).*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Baseline:** `review-r3` (`4ae73e3`) — Clean baseline — zero diff highlights.

---

## Review Map

- Abstract
- Introduction
- Bosonic Projector Quantum Monte Carlo
- Sign-Problem-Free Criterion
- Frustrated Two-Flavor Bose-Hubbard Model
- Triangular Lattice
- Kagome Lattice
- Concluding Remarks
- Acknowledgments
- Data availability
- Code availability

---

## Abstract

The sign problem stands as a fundamental barrier to numerically exact quantum Monte Carlo simulations of strongly interacting quantum matter, with geometrical frustration making zero-temperature bosonic phases especially elusive. Here we establish a sign-problem-free bosonic projector quantum Monte Carlo framework that accesses ground states at fixed particle number. Propagating trial condensates that remain closed under one-body imaginary-time evolution reduces many-boson overlaps, equal-time observables, and local updates to single-particle vector operations, avoiding matrix inversions and chemical-potential restrictions while achieving quadratic scaling in lattice size. We prove that time-reversal symmetry guarantees strictly non-negative configuration weights even on frustrated lattices. Applying this framework to frustrated two-flavor Bose-Hubbard models, we determine the ground-state phase diagrams on triangular and kagome lattices, uncovering compressible self-bound superfluid droplets obeying universal power-law scaling alongside flat-band hexagonal collapse competing with pair superfluidity. Our work opens a scalable, unbiased route to strongly correlated frustrated bosonic matter.

---

## Introduction

Understanding strongly interacting quantum many-body systems remains a central challenge across modern physics. Geometrically frustrated bosons host rich zero-temperature phases, spanning supersolids, self-bound quantum droplets, chiral superfluids, fractional quantum Hall liquids, and quantum spin liquids [1–16]. Experiments in ultracold atoms, dipolar gases, and Rydberg arrays now realize frustrated Bose-Hubbard models with single-site resolution [17–32]. Yet determining unbiased ground states in two spatial dimensions remains difficult. Tensor-network and variational methods provide benchmarks on cylinders and restricted wave-function manifolds [33–44], while world-line and stochastic-series-expansion quantum Monte Carlo (QMC) [45–51] build weights from local matrix elements. Whenever hopping frustrates closed loops, destructive interference produces negative weights and an exponential sign problem [52–60], confining sign-free local-basis simulations to special dimer and spin models [61–65].

Auxiliary-field QMC bypasses local matrix elements by decoupling interactions through a Hubbard-Stratonovich transformation and evaluating weights globally [66–73]. In fermionic systems, global antiunitary symmetries and algebraic positivity structures protect non-negative weights across wide classes of correlated models [74–91], complemented by contour and basis-rotation techniques [92–95]. Extending global symmetry principles to finite-temperature bosons recently opened a sign-free route into frustrated regimes [96, 97]. Reaching ground states at arbitrary density calls for a fixed-particle-number projector formulation [98–103], because grand-canonical bosonic traces sum over unbounded occupations and diverge once the chemical potential exceeds the single-particle band bottom [104–106]. Two obstacles have stood in the way: generic many-boson overlaps evaluate to exponentially costly matrix permanents [107], and no general symmetry criterion has protected weight positivity in bosonic projection.

In this Letter, we resolve both obstacles by establishing a sign-problem-free bosonic projector QMC (BPQMC) framework built on condensate trial states. Because a single-orbital condensate remains closed under one-body imaginary-time evolution, configuration overlaps, equal-time correlations, and local updates reduce to single-particle vector operations with quadratic scaling in lattice size and zero matrix inversions. We prove a unified time-reversal symmetry positivity criterion for bosonic permanents, revealing an intrinsic duality with fermionic Kramers determinants. Applying BPQMC to frustrated two-flavor Bose-Hubbard models on triangular and kagome lattices, we uncover compressible self-bound superfluid droplets obeying universal power-law scaling [11, 108–113] and flat-band hexagonal collapse [114, 115] competing with pair superfluidity, a bosonic counterpart to charge-$4e$ superconductivity [116–120].

---

## Bosonic Projector Quantum Monte Carlo

Projector QMC extracts the ground state of an interacting bosonic Hamiltonian $\hat H$ by evolving a fixed-particle-number trial state $|\Phi_T\rangle$ over imaginary time $2\theta$, converging to exact ground-state expectation values as $\theta \to \infty$ whenever $|\Phi_T\rangle$ has nonzero overlap with the ground state. Splitting $e^{-2\theta \hat H}$ into $N_\tau$ short imaginary-time steps $\Delta\tau = 2\theta/N_\tau$ and applying a Hubbard-Stratonovich transformation [66, 67] decouples two-body interactions at each step into a fluctuating one-body potential coupled to real auxiliary fields $\phi$, expressing $\langle \Phi_T | e^{-2\theta \hat H} | \Phi_T \rangle$ as an integral over $\phi$ of Gaussian field weights times the overlap under a purely one-body evolution operator $\hat U(2\theta,0)$ (SM Sec. I [121]).

To bypass exponential matrix permanents, we initialize $N_b$ bosons in a single normalized orbital vector $P$ across $N$ sites, forming $|\Phi_T^{(1)}(P)\rangle = (N_b!)^{-1/2}(\hat{\boldsymbol{a}}^\dagger P)^{N_b} |0\rangle$. Because every boson occupies the same orbital, one-body propagation simply evolves that single-particle vector while keeping all $N_b$ bosons condensed in one propagated orbital at every step [121]. With single-particle propagation matrix $\mathcal{B}(2\theta,0)$, the $N_b$-boson overlap collapses onto a vector inner product raised to the power $N_b$:

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \left[ P^\dagger \mathcal{B}(2\theta,0) P \right]^{N_b}. \tag{1}
$$

This condensate closure streamlines the entire simulation. At intermediate imaginary time $\tau$, forward and backward evolution map the initial state onto propagated orbital vectors $P_R(\tau)$ and $P_L(\tau)$. The equal-time Green's function factorizes into their outer product, yielding closed-form $n$-body correlations [121]. A local auxiliary-field update modifies one potential site and evaluates the exact weight ratio in $O(1)$ scalar arithmetic without matrix inversions. Advancing $P_R(\tau)$ and $P_L(\tau)$ across $N_\tau$ steps uses only matrix-vector products at $O(N_\tau N^2)$ sweep cost, or $O(N_\tau N)$ for sparse hopping, while periodic vector normalization prevents numerical overflow even for millions of bosons (SM Sec. I B [121]).

---

## Sign-Problem-Free Criterion

Consider a general multi-mode bosonic system with creation operators $\hat{\boldsymbol{\psi}}^\dagger$ and an antiunitary time-reversal operator $\Theta = U\mathcal{K}$ satisfying $\Theta^2 = +I$. Pairing any orbital $P$ with its time-reversal partner $\Theta P$ defines the unified trial state

$$
|\Phi_T(P)\rangle
    = \mathcal{N} \left(\hat{\boldsymbol{\psi}}^\dagger P\right)^{N_b}
      \left(\hat{\boldsymbol{\psi}}^\dagger \Theta P\right)^{N_b} |0\rangle, \tag{2}
$$

with normalization $\mathcal{N} > 0$. When $\Theta P = P$, Eq. (2) reduces to a single-orbital condensate $(\hat{\boldsymbol{\psi}}^\dagger P)^{2N_b}|0\rangle$ of even boson number; when $\Theta = \sigma_x \mathcal{K}$ swaps two decoupled flavors $\hat{\boldsymbol{a}}$ and $\hat{\boldsymbol{b}}$, it becomes the conjugate product $(N_b!)^{-1}(\hat{\boldsymbol{a}}^\dagger P)^{N_b}(\hat{\boldsymbol{b}}^\dagger P^*)^{N_b}|0\rangle$, retaining $O(N_\tau N^2)$ vector scaling.

> **Theorem 1 (Sign-problem-free criterion).** *Assume that all Hubbard-Stratonovich-decoupled one-body slices share a time-reversal symmetry $\Theta$ with $\Theta^2 = +I$. Then for any trial state $|\Phi_T(P)\rangle$ in Eq. (2), every auxiliary-field configuration weight is real and non-negative, rendering BPQMC sign-problem-free.*

Weight positivity follows directly from how $\Theta$ constrains single-particle transition amplitudes under $\mathcal{B} = \mathcal{B}(2\theta,0)$. Antiunitary invariance implies $\langle \Theta\phi | \mathcal{B} | \Theta\psi \rangle = \langle \phi | \mathcal{B} | \psi \rangle^*$. Bosons in $P$ and $\Theta P$ either stay within their orbital with amplitude $\alpha = P^\dagger \mathcal{B} P$ or scatter between partners with amplitude $\beta = P^\dagger \mathcal{B}(\Theta P)$. Because $\Theta(\Theta P) = +P$ under $\Theta^2 = +I$, the reverse amplitudes equal $(\Theta P)^\dagger \mathcal{B}(\Theta P) = \alpha^*$ and $(\Theta P)^\dagger \mathcal{B} P = \beta^*$. Summing over $k$ cross-partner exchanges evaluates the $2N_b$-boson permanent as a sum of non-negative terms [121]:

$$
\langle \Phi_T(P) | \hat U(2\theta,0) | \Phi_T(P) \rangle
    \propto \sum_{k=0}^{N_b} \binom{N_b}{k}^2 |\alpha|^{2(N_b-k)} |\beta|^{2k} \ge 0. \tag{3}
$$

When $\Theta P = P$, $\alpha = \beta \in \mathbb{R}$ gives $[P^\dagger \mathcal{B} P]^{2N_b} \ge 0$; when cross-flavor hopping vanishes ($\beta = 0$), Eq. (3) reduces to $|\alpha|^{2N_b} \ge 0$. When the two flavors evolve without inter-flavor hopping ($\mathcal{B}_b = \mathcal{B}_a^*$), weight positivity holds even more broadly for any partner-paired many-body trial state $|\Psi\rangle_a \otimes |\Psi^*\rangle_b$; when inter-flavor hopping mixes all modes under $\Theta^2 = +I$, Eq. (2) forms the most general universal sign-free condensate trial state (SM Sec. II [121]). Quantum statistics also selects opposite time-reversal classes: for $N_b = 1$, $\Theta^2 = -I$ flips the reverse amplitude to $-\beta^*$, making the fermionic Kramers determinant $|\alpha|^2 + |\beta|^2 \ge 0$ positive [75, 80, 82] while rendering the bosonic permanent $|\alpha|^2 - |\beta|^2$ indefinite.

---

## Frustrated Two-Flavor Bose-Hubbard Model

We now investigate frustrated interacting bosons on two-dimensional lattices via the two-flavor Bose-Hubbard Hamiltonian

$$
\begin{aligned}
    \hat H ={}& t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) \\
    &+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
    + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2,
\end{aligned} \tag{4}
$$

with frustrated nearest-neighbor hopping $t > 0$, balanced populations $N_a = N_b$, and filling $n = N_{\mathrm{tot}}/N$ ($N_{\mathrm{tot}} = 2N_b$). Repulsive $U_1 \ge 0$ penalizes local flavor imbalance via opposite imaginary onsite potentials, whereas attractive $U_2 \le 0$ couples to total density via a shared real potential. Both channels preserve $\Theta = \sigma_x \mathcal{K}$ ($\Theta^2 = +I$), ensuring sign-free simulations across the entire $(U_1 \ge 0, U_2 \le 0)$ plane, in quantitative agreement with exact diagonalization on small clusters (SM Fig. S1 [121]). We track spatial localization through the inverse participation ratio $\mathrm{IPR} = \sum_i \langle \hat n_{a,i}^2\rangle / N_b^2$, which scales as $1/M$ over $M$ occupied sites and defines spatial extent $\xi = \mathrm{IPR}^{-1/2}$ and internal density $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$. Single-particle and pair condensation are probed via real-space correlations $C_{\mathrm{SF}}(\boldsymbol{r}), C_{\mathrm{PSF}}(\boldsymbol{r})$, momentum-space structure factors $S_{\mathrm{SF}}(\boldsymbol{k}), S_{\mathrm{PSF}}(\boldsymbol{k})$, and dimensionless correlation-length ratios $R_{\mathrm{SF}}(\boldsymbol{k}), R_{\mathrm{PSF}}(\boldsymbol{k})$ that approach $1$ in a long-range condensate and $0$ without global phase order (SM Secs. III and IV [121]).

> **FIG. 1. Triangular-lattice phase diagrams, frustrated $\pm\boldsymbol{K}$ superfluidity, and compressible superfluid droplets ($t=1$).** (a) $U_1$–$n$ phase diagram at $U_2=0$ ($L=36$) colored by $R_{\mathrm{SF}}(\boldsymbol{K})$. (b) $U_1$–$U_2$ phase diagram at $n=2$ ($L=36$) on the shared $R_{\mathrm{SF}}(\boldsymbol{K})$ scale. (c) Real-space correlation $C_{\mathrm{SF}}(\boldsymbol{r})$ in the superfluid droplet ($L=36$, $n=32$, $U_1=5$), revealing a circular self-bound core with $120^\circ$ phase oscillations in vacuum. (d) Radial profile $C_{\mathrm{SF}}(r)/C_{\mathrm{SF}}(0)$ along $\cos(\boldsymbol{K}\cdot\boldsymbol{r})=+1$ ($L=36$), contrasting uniform superfluid order ($U_1=0.05$, $n=1$) with droplet localization ($U_1=5$, $n=32$). (e) Finite-size scaling of $R_{\mathrm{SF}}(\boldsymbol{K})$ at $n=2$ from $L=12$ to $48$. (f) Collapse of $\xi (U_1/t)^{1/6}$ versus $N_{\mathrm{tot}}$ ($L=21$, $U_1 = 50$ to $100$) onto the $N_{\mathrm{tot}}^{1/6}$ power law (dashed line).

---

## Triangular Lattice

On the triangular lattice ($N = L^2$) with frustrated hopping $t > 0$, the single-particle dispersion reaches degenerate minima at the Brillouin-zone corners $\pm\boldsymbol{K}$ [SM Fig. S2(a) [121]]. Simulations up to $60\times 60$ sites ($t = 1$) reveal two regimes at $U_2 = 0$ [Fig. 1(a)]. At weak $U_1$, bosons form a frustrated uniform superfluid condensing at $\pm\boldsymbol{K}$ with non-decaying correlations across the lattice [Fig. 1(d),(e) and SM Fig. S2(b) [121]]; $1/L$ extrapolation up to $L = 48$ confirms $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$ and finite thermodynamic condensate fraction without competing supersolid or pair order [Fig. 1(e) and SM Fig. S2(c) [121]]. At stronger $U_1$, bosons self-bind into a circular superfluid droplet of diameter $\xi \ll L$ surrounded by empty lattice [Fig. 1(c),(d)]. Phase coherence across the lattice vanishes, while sign-alternating correlations $C_{\mathrm{SF}}(\boldsymbol{r})$ inside the core show that the droplet interior retains local $120^\circ$ ($\pm\boldsymbol{K}$) superfluid order. Unlike incompressible Lee-Huang-Yang quantum droplets pinned to a saturation density [11, 108–113, 122–128], these lattice droplets are strongly compressible, with $\xi$ and $n_{\mathrm{eff}}$ independent of $L$ once $\xi \ll L$ [SM Fig. S3(b) [121]].

Self-binding under purely repulsive $U_1 (\hat n_{a,i} - \hat n_{b,i})^2$ stems from relative-density zero-point fluctuations. In an uncorrelated condensate of $N_{\mathrm{tot}}$ bosons, independent Poisson fluctuations create local flavor mismatches costing $\sim U_1 N_{\mathrm{tot}}$. At strong coupling ($U_1 n_{\mathrm{eff}} \gg t$), quantum correlations lock the two flavors locally ($n_{a,i} \approx n_{b,i}$) to cancel this bare repulsion, leaving a zero-point energy $\sim \sqrt{t U_1 n_{\mathrm{eff}}}$ per droplet site (SM Sec. III [121]). With $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$, summing over all $\sim \xi^2$ droplet sites gives a total fluctuation cost $\xi^2 \sqrt{t U_1 N_{\mathrm{tot}}/\xi^2} = \xi \sqrt{t U_1 N_{\mathrm{tot}}}$ linear in $\xi$: shrinking the droplet removes fluctuating sites faster than per-site zero-point energy grows, producing inward confinement. Balancing this linear confinement against the outward kinetic localization cost $\sim t N_{\mathrm{tot}}/\xi^2$ yields

$$
\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
    n_{\mathrm{eff}} \sim \left(\frac{U_1}{t}\right)^{1/3} N_{\mathrm{tot}}^{2/3}. \tag{5}
$$

Strong-coupling data from $U_1 = 50$ to $100$ across nearly two decades in $N_{\mathrm{tot}}$ collapse onto Eq. (5) [Fig. 1(f) and SM Fig. S3(c) [121]], giving $\alpha = 0.165(2)$ and $\beta = 0.176(9)$ in $\xi \propto N_{\mathrm{tot}}^\alpha U_1^{-\beta}$. Because the droplet excess energy $\sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$ is subextensive, fixed-filling scans show a downward finite-size crossover $U_{1,c}(L)$ with increasing $L$ [Fig. 1(e)], while attractive $U_2 < 0$ adds $-\,|U_2| N_{\mathrm{tot}}^2/\xi^2$ to trigger single-site collapse [Fig. 1(b) and SM Fig. S4 [121]].

> **FIG. 2. Kagome-lattice phase diagrams, pair superfluidity, and flat-band hexagonal collapse ($t=1$).** (a) $U_1$–$n$ phase diagram at $U_2=0$ ($L=12$) colored by $\mathrm{IPR}$, separating the pair superfluid from hexagonal collapse ($\mathrm{IPR} \approx 1/6$). (b) $U_1$–$U_2$ phase diagram at $n=2$ ($L=12$) on the shared $\mathrm{IPR}$ scale, showing the pair superfluid, hexagonal collapse, and single-site collapse ($\mathrm{IPR} \approx 1$). (c) Structure factors $S_{\mathrm{PSF}}(\boldsymbol{k})/n^2$ and $S_{\mathrm{SF}}(\boldsymbol{k})/n$ along $\boldsymbol{M}\to\boldsymbol{\Gamma}\to\boldsymbol{K}\to\boldsymbol{M}$ in the pair superfluid ($L=48$, $n=20$, $U_1=10^{-3}$). (d) Radial correlations at the same point ($L=48$), showing a long-range $C_{\mathrm{PSF}}(r)/n^2$ plateau and vanishing $C_{\mathrm{SF}}(r)/n$. (e) Finite-size scaling of $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ at $n=2$ from $L=12$ to $36$. (f) Compact flat-band eigenstate $|\psi_{\mathrm{hex}}\rangle$ ($\varepsilon_{\mathrm{flat}} = -2t$), whose alternating $(+,-,+,-,+,-)$ amplitudes cancel exterior hopping.

---

## Kagome Lattice

On the kagome lattice ($N = 3L^2$) with frustrated hopping $t > 0$, destructive interference on corner-sharing triangles flattens the entire lowest single-particle band to $-2t$ [SM Fig. S5(a) [121]] [114]. Lacking a unique kinetic minimum, single bosons lose long-range phase coherence under weak interactions. Repulsive $U_1 (\hat n_{a,i} - \hat n_{b,i})^2$ instead binds opposite flavors into local $ab$ pairs ($\hat n_{a,i} = \hat n_{b,i}$): a lone single-boson hop costs $2U_1$, whereas second-order virtual co-hopping moves an $ab$ pair with a negative, unfrustrated effective amplitude $\sim -t^2/U_1 < 0$. This inverted pair dispersion opens a unique dispersive minimum at $\boldsymbol{\Gamma} = \boldsymbol{0}$ [SM Fig. S5(b) [121]], stabilizing a uniform pair superfluid [116, 117, 129–135]. Up to $L = 48$ ($6912$ sites), $S_{\mathrm{PSF}}(\boldsymbol{k})/n^2$ peaks sharply at $\boldsymbol{\Gamma}$ and $C_{\mathrm{PSF}}(r)/n^2$ plateaus across the system while $S_{\mathrm{SF}}(\boldsymbol{k})/n$ and $C_{\mathrm{SF}}(r)/n$ vanish [Fig. 2(c),(d)], and $1/L$ extrapolation confirms $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$ and finite thermodynamic pair-condensate density with zero single-particle order [Fig. 2(e) and SM Fig. S6(a) [121]]. This state realizes the bosonic counterpart of charge-$4e$ superconductivity, where four-fermion composite quartets condense while two-fermion Cooper pairs remain phase-disordered [118–120, 136–140]. Whereas vestigial charge-$4e$ order in pair-density-wave and kagome superconductors is commonly sought at finite temperature through thermal melting of subsidiary orders [118, 119, 137, 139], flat-band destructive interference here quenches single-boson condensation directly in the ground state while coherent virtual co-hopping stabilizes a macroscopic pair condensate at zero temperature.

Increasing $U_1$ at $U_2 = 0$ drives a sharp transition from the uniform pair superfluid into hexagonal collapse, where all bosons localize onto one six-site hexagon with $\mathrm{IPR} \approx 1/6$ [Fig. 2(a) and SM Fig. S7(a) [121]]. The kagome flat band is spanned by compact eigenstates confined to one hexagon with alternating amplitudes $(+,-,+,-,+,-)$ whose outward hops cancel on every exterior triangle [Fig. 2(f)] [114, 115]. Occupying one hexagon shrinks fluctuating sites from $3L^2$ to $6$ at zero kinetic penalty, keeping every boson at $-2t$. Compressing below six sites breaks destructive interference: a single-site state has zero hopping expectation and incurs an extensive kinetic barrier $+2t N_{\mathrm{tot}}$ that outweighs subextensive fluctuation gains at $U_2 = 0$. Kinetic frustration thus arrests collapse rigidly at six sites ($\mathrm{IPR} = 1/6$), while tighter clusters appear only at tiny particle numbers ($N_b \lesssim 40$) and vanish at fixed filling as $L \to \infty$ [SM Fig. S7(b) [121]]. Turning on attractive $U_2 < 0$ supplies a super-extensive single-site binding gain $-\frac{5}{6}|U_2| N_{\mathrm{tot}}^2$ relative to a hexagon, overcoming the $+2t N_{\mathrm{tot}}$ barrier once $|U_2| N_{\mathrm{tot}} \gtrsim t$ and driving single-site collapse ($\mathrm{IPR} \approx 1$) [Fig. 2(b) and SM Fig. S8(b) [121]].

---

## Concluding Remarks

In summary, we have established a sign-problem-free BPQMC framework that resolves both the exponential permanent bottleneck and the ground-state sign problem of frustrated interacting bosons. For over four decades, auxiliary-field and projector QMC have served as foundational unbiased engines for correlated fermions [68, 72, 75, 82, 98], whereas bosonic QMC remained tied to local world-line and stochastic-series-expansion representations that fail under geometric frustration [45, 46, 54]. Together with finite-temperature BAFQMC [96], our canonical projector formulation completes the bosonic half of auxiliary-field QMC, replacing local matrix-element positivity with global antiunitary symmetry. Exploiting the vector closure of bosonic condensates eliminates chemical-potential bounds and matrix inversions altogether, achieving quadratic scaling in lattice size and unlocking exact ground-state simulations across thousands of frustrated sites and millions of bosons, while our $\Theta^2 = +I$ positivity criterion reveals an intrinsic duality with $\Theta^2 = -I$ fermionic Kramers determinants.

Beyond this methodological advance, BPQMC uncovers rich zero-temperature physics across archetypal frustrated lattices. On the triangular lattice, repulsive relative-density zero-point fluctuations bind bosons into compressible superfluid droplets obeying universal $N_{\mathrm{tot}}^{1/6}$ scaling, establishing a self-binding mechanism distinct from incompressible Lee-Huang-Yang droplets [11, 109, 113]. On the kagome lattice, flat-band destructive interference suppresses single-boson condensation while lifting frustration for virtual pair co-hopping to stabilize uniform pair superfluidity [118, 119], before strong coupling drives kinetically arrested hexagonal collapse. Both regimes provide quantitative benchmarks directly accessible to two-component ultracold atoms in triangular and kagome optical lattices, Rydberg arrays, and dipolar quantum simulators [19, 21, 27, 29, 30, 32].

Looking ahead, BPQMC opens a general numerical avenue toward long-standing open questions in strongly correlated quantum matter. Across two and three spatial dimensions, fierce competition between kinetic frustration and strong interactions has fueled decades of debate over whether bosons can form gapless Bose metals without condensation [141, 142], symmetry-protected and fractionalized topological phases [143–146], vestigial multi-boson condensates [118, 119, 137], and unconventional quantum critical points beyond the Landau-Ginzburg-Wilson paradigm [15, 147–150]. As detailed in SM Sec. V [121], our $\Theta^2 = +I$ projector framework encompasses wide families of frustrated Hamiltonians—spanning plaquette ring-exchange models, opposite-flux gauge and spin-orbit-coupled lattices, long-range dipolar and moir\'e excitonic bilayers, and three-dimensional pyrochlore flat-band systems [23, 151–153]—whose complex amplitudes defeat local-basis QMC and whose dense ground states or real auxiliary-field channels lie beyond grand-canonical bosonic trace bounds. Just as determinant QMC transformed the study of correlated electrons across four decades, sign-problem-free bosonic projector QMC establishes a scalable first-principles foundation for discovering zero-temperature quantum phases across frustrated bosonic, magnetic, and synthetic matter.

---

## Acknowledgments

We thank Lei Wang for helpful discussions. Y.-K.Y. and Z.-X.L. are supported by the National Natural Science Foundation of China under Grant Nos. 12347107 and 12474146, and Beijing Natural Science Foundation under Grant No. JR25007. Z.-X.L. is supported by the New Cornerstone Investigator Program. The core ideas of this work were conceived by the authors, who used Anthropic's Claude 4 series (Claude Opus 4.1), OpenAI's GPT-5 through GPT-6.1 models (including GPT-5-Codex, GPT-5.1-Codex-Max, GPT-5.4, and GPT-6.1 Sol), and Google's Gemini Neon and Gemini Carbon models to assist with discussions, mathematical derivations, code development, and manuscript preparation. The authors understand and have independently verified all derivations, codes, numerical results, and text, and take full responsibility for the entire work.

---

## Data availability

The curated phase-diagram datasets, exact-diagonalization checks, and plotting scripts are available in the BPQMC-paper repository and Ref. [154].

---

## Code availability

The BPQMC Fortran/MPI solver is available under the MIT license in Ref. [154].
