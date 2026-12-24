# Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`main.tex`](../main.tex) with diff highlights against `initial` (`none`). Highlight any sentence or formula to leave inline comments; canonical edits are applied to `main.tex`, compiled to `pdf/main.pdf` and diff PDFs, and refreshed via `scripts/sync-review.py` (see [`review/README.md`](README.md)).*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Diff highlight vs `initial` (`none`):** blue box = changed (55 blocks), plain text = unchanged (0 blocks).

---

## Review Map

- Abstract $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Introduction $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Rank-1 and Rank-2 BPQMC Formalism $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Time-Reversal Symmetry Sign-Free Criterion $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Frustrated Two-Flavor Bose-Hubbard Model $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Triangular-Lattice Phase Diagram and Droplet Scaling $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Kagome-Lattice Phase Diagram and Flat-Band Collapse $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Concluding Remarks $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Acknowledgments $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Data availability $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- Code availability $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$

---

## Abstract

> [!NOTE]
> Auxiliary-field formulations provide a general symmetry route to sign-problem-free simulations of frustrated bosons, yet grand-canonical formulations face strict chemical-potential bounds for trace convergence and cubic matrix-update scaling that hinder access to dense zero-temperature phases. Here we formulate a sign-problem-free bosonic projector quantum Monte Carlo (BPQMC) algorithm at fixed particle number using rank-1 and rank-2 product trial states. Because a rank-1 bosonic state remains closed under one-body Gaussian propagation, configuration overlaps reduce to scalar products of propagated single-particle vectors, eliminating chemical-potential bounds and lowering the sweep complexity from $O(N_{\tau} N^{3})$ to $O(N_{\tau} N^{2})$. We prove that time-reversal symmetry with $\Theta^{2}=+I$ guarantees strictly non-negative configuration weights in both rank-1 (for even particle number) and rank-2 formulations, including general cross-flavor couplings governed by bosonic permanents. Benchmarks against exact diagonalization confirm the accuracy of the algorithm, and large-scale simulations map the ground-state phase diagrams of two-flavor frustrated Bose-Hubbard models on triangular lattices up to $60\times 60$ sites and kagome lattices up to $36\times 36\times 3$ sites, revealing compressible self-bound superfluid droplets with power-law size scaling on the triangular lattice and a transition from a pair superfluid to hexagonal and single-site collapsed phases on the kagome lattice.

---

## Introduction

> [!NOTE]
> Geometrical frustration in interacting bosonic systems stabilizes rich zero-temperature quantum phases, spanning chiral superfluids, supersolids, quantum droplets, fractional quantum Hall liquids, and quantum spin liquids [1–16]. Reaching unbiased, numerically exact ground states in two spatial dimensions remains a central challenge. Variational and tensor-network approaches provide powerful benchmarks on quasi-one-dimensional cylinders and restricted wave-function manifolds [4, 17–20], whereas quantum Monte Carlo (QMC) methods access large isotropic two-dimensional lattices [21–25]. However, conventional world-line and stochastic-series-expansion algorithms assemble statistical weights from local matrix elements, so frustrated hopping amplitudes generate negative loop contributions and an exponential sign problem [26–32].
>
> Auxiliary-field quantum Monte Carlo (AFQMC) decouples interactions through a Hubbard-Stratonovich (HS) transformation and shifts sign analysis from local matrix elements to global symmetries of the decoupled one-body propagator [33–52]. Extending this symmetry strategy to bosons, recent bosonic AFQMC (BAFQMC) work proved that time-reversal symmetry (TRS) and reflection positivity yield strictly positive thermal trace weights even on frustrated lattices [53, 54]. Yet grand-canonical bosonic traces $\operatorname{Tr}\exp[-\beta(\hat H-\mu\hat N)]$ face two structural bottlenecks when targeting dense zero-temperature phases. Trace convergence across arbitrary auxiliary fields bounds the chemical potential below the free band edge ($\mu < \varepsilon_{\min}$) [53, 55], while determinant updates across $N$ lattice sites and $N_{\tau}$ imaginary-time slices require $O(N_{\tau} N^{3})$ operations per sweep [53, 56, 57].
>
> Ground-state projector QMC targets zero-temperature physics directly in a fixed particle-number sector by propagating a trial state along imaginary time [25, 58–61]. Because a fixed-$N_b$ overlap is a finite-degree polynomial of propagated single-particle amplitudes, it remains finite across all densities and interactions without chemical-potential bounds. The remaining hurdle is computational complexity and sign-problem control, since generic bosonic Fock overlaps require matrix permanents whose exact evaluation scales exponentially [62].
>
> In this Letter, we resolve both obstacles by formulating a sign-problem-free bosonic projector QMC (BPQMC) algorithm built on rank-1 and rank-2 product trial states. Because a rank-1 condensate state remains closed under one-body Gaussian propagation, configuration overlaps, Green's functions, and local Metropolis updates reduce to $N$-component vector operations, removing matrix inversions and cutting the sweep cost to $O(N_{\tau} N^{2})$. We prove that antiunitary TRS with $\Theta^{2}=+I$ guarantees non-negative weights for both rank-1 overlaps (at even boson number) and general rank-2 bosonic permanents, clarifying a sharp algebraic distinction from fermionic Kramers determinants. Applying BPQMC to two-flavor frustrated Bose-Hubbard models on triangular lattices up to $60\times 60$ sites and kagome lattices up to $36\times 36\times 3$ sites, we uncover compressible self-bound superfluid droplets [9, 10, 63, 64] with universal power-law scaling on the triangular lattice and a flat-band hexagonal collapse [65] competing with charge-$4e$-like pair superfluidity [66–71] on the kagome lattice.

---

## Rank-1 and Rank-2 BPQMC Formalism

> [!NOTE]
> Projector QMC extracts the ground-state expectation value of an observable $\hat O$ from
>
> $$
> \langle \hat O \rangle = \lim_{\theta\to\infty} \frac{\langle \Phi_T | e^{-\theta\hat H}\hat O e^{-\theta\hat H} | \Phi_T \rangle}{\langle \Phi_T | e^{-2\theta\hat H} | \Phi_T \rangle}, \tag{1}
> $$
>
> provided the trial state $|\Phi_T\rangle$ has nonzero overlap with the ground state in the fixed particle-number sector. We consider interacting bosonic Hamiltonians $\hat H = \hat H_0 + \sum_\gamma g_\gamma \hat O_\gamma^2$ with quadratic part $\hat H_0$ and Hermitian one-body operators $\hat O_\gamma$. Discretizing the projection interval $2\theta = L_\tau \Delta\tau$ into $L_\tau$ slices and applying a Hubbard-Stratonovich transformation [33, 34] yields
>
> $$
> e^{-\Delta\tau g_\gamma \hat O_\gamma^2}
>     = \int \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\,
>     e^{-\frac{1}{2}\phi^2 + \alpha_\gamma \phi \hat O_\gamma}, \tag{2}
> $$
>
> where $\alpha_\gamma = \mathrm{i}\sqrt{2\Delta\tau g_\gamma}$ for repulsive channels ($g_\gamma > 0$) and $\alpha_\gamma = \sqrt{-2\Delta\tau g_\gamma}$ for attractive channels ($g_\gamma < 0$). Collecting all slice factors into the one-body propagator $\hat U(\tau_2,\tau_1) = \prod_{\ell} e^{-\hat{\boldsymbol{\psi}}^\dagger h_\ell(\phi_\ell)\hat{\boldsymbol{\psi}}}$ over $N_{\mathrm{m}}$ single-particle modes yields the partition sum $\langle \Phi_T | e^{-2\theta\hat H} | \Phi_T \rangle = \int \mathcal{D}\phi\, P_{\mathrm{HS}}(\phi) \langle \Phi_T | \hat U(2\theta,0) | \Phi_T \rangle$ with Gaussian prior $P_{\mathrm{HS}}(\phi) = \prod_\ell (2\pi)^{-1/2} e^{-\phi_\ell^2/2}$.
>
> The decisive algebraic property enabling $O(N_\tau N^2)$ scaling is the closure of a rank-1 bosonic trial state under one-body propagation. For $N_b$ bosons occupying a single-particle column vector $P \in \mathbb{C}^{N}$, define
>
> $$
> |\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle, \tag{3}
> $$
>
> where $\hat{\boldsymbol{a}}^\dagger = (\hat a_1^\dagger, \ldots, \hat a_N^\dagger)$. As proved step by step in Sec. II of the Supplemental Material (SM) [72], commuting each creation factor through a one-body Gaussian propagator gives
>
> $$
> e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
>     = |\Phi_T^{(1)}(e^{-T} P)\rangle, \tag{4}
> $$
>
> and the overlap of two rank-1 states with vectors $P_L$ and $P_R$ evaluates analytically to $(P_L^\dagger P_R)^{N_b}$. Defining the single-particle propagator $\mathcal{B}(\tau_2,\tau_1) = \prod_{\ell} e^{-h_\ell(\phi_\ell)}$ and the propagated vectors $P_R(\tau) = \mathcal{B}(\tau,0)P$ and $P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau)$, the configuration overlap reduces to a single scalar inner product raised to power $N_b$:
>
> $$
> \langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
>     = \left[ P^\dagger \mathcal{B}(2\theta,0) P \right]^{N_b}. \tag{5}
> $$
>
> By source differentiation of Eq. (5), the equal-time Green's function $G_{ij}(\tau) = \langle \hat a_i \hat a_j^\dagger \rangle_\phi$ at fixed field configuration $\phi$ takes a pure rank-1 outer-product form:
>
> $$
> \overline{G}_{ij}(\tau) \equiv G_{ij}(\tau) - \delta_{ij}
>     = \langle \hat a_j^\dagger \hat a_i \rangle_\phi
>     = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)}. \tag{6}
> $$
>
> Normal-ordered $n$-body observables follow from Eq. (6) via an exact rank-1 combinatorial prefactor [72].
>
> Local Metropolis updates also operate strictly at vector cost. Changing an onsite field $\phi_i(\tau) \to \phi_i'(\tau)$ inserts a diagonal factor $I_N + \Delta$ with a single nonzero entry $\Delta_i = e^{-(h_i' - h_i)} - 1$ at site $i$. Expanding the updated overlap yields the exact weight ratio
>
> $$
> \begin{aligned}
>     \frac{\langle \Phi_T^{(1)} | \hat U'(2\theta,0) | \Phi_T^{(1)} \rangle}{\langle \Phi_T^{(1)} | \hat U(2\theta,0) | \Phi_T^{(1)} \rangle}
>     &= \left[ 1 + \frac{\Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)} \right]^{N_b} \\
>     &= \left[ 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau) \right]^{N_b},
> \end{aligned} \tag{7}
> $$
>
> requiring $O(1)$ arithmetic per site update. Upon acceptance, only one entry of $P_R(\tau)$ (or $P_L^\dagger(\tau)$) and the scalar overlap are updated, while single-slice propagation costs $O(N^2)$ (or $O(N)$ for sparse hopping), avoiding $O(N^3)$ inversions. Periodic norm rescaling cancels identically in Eqs. (6) and (7) and prevents overflow [72].
>
> For two-flavor bosonic models with conserved flavor numbers $N_a = N_b$, we introduce a conjugate rank-2 product trial state:
>
> $$
> |\Phi_T^{(2)}(P)\rangle
>     = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b}
>       \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle. \tag{8}
> $$
>
> When the decoupled single-particle propagators satisfy $\mathcal{B}_b = \mathcal{B}_a^*$, the overlap factorizes into a non-negative modulus squared:
>
> $$
> W(\phi) = P_{\mathrm{HS}}(\phi) \left| P^\dagger \mathcal{B}_a(2\theta,0) P \right|^{2 N_b} \ge 0. \tag{9}
> $$
>
> The same local update ratio Eq. (7) enters Eq. (9) through $|r_b|^2$, keeping the full sweep complexity at $O(N_\tau N^2)$.

---

## Time-Reversal Symmetry Sign-Free Criterion

> [!NOTE]
> We now establish the general symmetry criterion protecting weight positivity in BPQMC. Let $\Theta = U \mathcal{K}$ be an antiunitary time-reversal operator acting on the single-particle space, where $U$ is unitary and $\mathcal{K}$ denotes complex conjugation. Because $\Theta^2 = U U^* = \pm I$, the matrix $U$ is symmetric ($U^{\mathsf{T}} = U$) when $\Theta^2 = +I$ and antisymmetric ($U^{\mathsf{T}} = -U$) when $\Theta^2 = -I$.
>
> **Theorem 1 (Sign-problem-free criterion for BPQMC).** *Suppose all one-body slice matrices $h_\ell(\phi_\ell)$ in the HS-decoupled propagator share an antiunitary time-reversal symmetry $\Theta = U \mathcal{K}$ with $\Theta^2 = +I$ ($U^{\mathsf{T}} = U$). Then both a rank-1 trial state $|\Phi_T^{(1)}(P)\rangle$ satisfying $P = \Theta P$ at even boson number $N_b$ and a general rank-2 trial state $|\Phi_T^{(2)}(P, \Theta P)\rangle \propto (\hat{\boldsymbol{\psi}}^\dagger P)^{N_b} (\hat{\boldsymbol{\psi}}^\dagger \Theta P)^{N_b} |0\rangle$ at any $N_b \ge 1$ yield a real, non-negative configuration weight $W(\phi) \ge 0$.*
>
> To prove the rank-1 case, note that shared symmetry $U^{-1} \mathcal{B}^* U = \mathcal{B}$ together with $P = U P^*$ and $U^{\mathsf{T}} = U$ gives
>
> $$
> \left(P^\dagger \mathcal{B} P\right)^*
>     = P^{\mathsf{T}} \mathcal{B}^* P^*
>     = P^\dagger U \mathcal{B}^* U^\dagger P
>     = P^\dagger \mathcal{B} P \in \mathbb{R}. \tag{10}
> $$
>
> Raising this real scalar to an even power $N_b$ guarantees $[P^\dagger \mathcal{B}(2\theta,0) P]^{N_b} \ge 0$. For the rank-2 state $|\Phi_T^{(2)}\rangle \equiv |\Phi_T^{(2)}(P, \Theta P)\rangle$ under a two-component propagator $\mathcal{B}$ commuting with $\Theta$, define $\alpha = P^\dagger \mathcal{B} P$ and $\beta = P^\dagger \mathcal{B} (\Theta P)$. Then $\Theta^2 = +I$ enforces $(\Theta P)^\dagger \mathcal{B} (\Theta P) = \alpha^*$ and $(\Theta P)^\dagger \mathcal{B} P = \beta^*$. Expanding all bosonic contractions over permutations of $2N_b$ particles yields the symmetric permanent [72]
>
> $$
> \langle \Phi_T^{(2)} | \hat U(2\theta,0) | \Phi_T^{(2)} \rangle
>     \propto \sum_{k=0}^{N_b} \binom{N_b}{k}^2 |\alpha|^{2(N_b-k)} |\beta|^{2k} \ge 0. \tag{11}
> $$
>
> When cross-flavor hopping is absent and $\Theta$ swaps two flavors via $U = \sigma_x$ with $P$ supported on the first flavor, $\beta = 0$ and Eq. (11) reduces directly to Eq. (9).
>
> This result highlights a sharp contrast between bosonic permanents and fermionic determinants [39, 40, 45]. For antiunitary symmetry with $\Theta^2 = -I$, a single rank-1 state forces $P^\dagger (\Theta P) = 0$ and cannot satisfy $P = \Theta P$. Meanwhile, a rank-2 permanent acquires an alternating factor $(-1)^k$ in Eq. (11) from $U^{\mathsf{T}} = -U$ (for $N_b=1$, yielding $|\alpha|^2 - |\beta|^2$), which turns negative whenever $|\beta| > |\alpha|$, whereas the corresponding fermionic Kramers determinant yields $|\alpha|^2 + |\beta|^2 \ge 0$. Step-by-step proofs of Theorem 1 and the $\Theta^2 = -I$ breakdown appear in SM Sec. III [72].
>
> **FIG. 1. Bosonic projector QMC framework.** (a) Grand-canonical BAFQMC enforces $\mu < \varepsilon_{\min}$ and $O(N_{\tau} N^{3})$ determinant updates, whereas fixed-$N_b$ rank-1/rank-2 BPQMC evaluates polynomial overlaps free of chemical-potential bounds at $O(N_{\tau} N^{2})$ cost. (b) For the two-flavor Bose-Hubbard model Eq. (12), conjugate decoupling of $U_1 \ge 0$ and real decoupling of $U_2 \le 0$ preserve $\Theta^2 = +I$ symmetry, guaranteeing $W(\phi) \ge 0$ across frustrated triangular and kagome lattices.

---

## Frustrated Two-Flavor Bose-Hubbard Model

> [!NOTE]
> To explore frustrated bosonic ground states on large lattices, we apply rank-2 BPQMC to the canonical two-flavor Bose-Hubbard model,
>
> $$
> \begin{aligned}
>     \hat H ={}& t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) \\
>     &+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
>     + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2,
> \end{aligned} \tag{12}
> $$
>
> where $t > 0$ denotes frustrated nearest-neighbor hopping, $\hat n_{a,i} = \hat a_i^\dagger \hat a_i$, and $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$, with $N_a = N_b$ and total filling $n = 2N_b / N$. In Eq. (12), $U_1 \ge 0$ is the repulsive relative-density interaction and $U_2 \le 0$ is the attractive total-density interaction. Applying Eq. (2) decouples $U_1$ into opposite imaginary onsite potentials $\pm \mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}\hat n_{a/b,i}$ and $U_2$ into a shared real potential $\sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}(\hat n_{a,i}+\hat n_{b,i})$. Because both channels preserve the flavor-exchange TRS $\Theta = \sigma_x \mathcal{K}$ ($\Theta^2 = +I$), Theorem 1 guarantees strictly non-negative weights Eq. (9) across the entire $(U_1 \ge 0, U_2 \le 0, n)$ parameter space (Fig. 1).
>
> **FIG. 2. BPQMC versus exact diagonalization (ED).** Open-symbol BPQMC means match solid-line QuSpin ED curves for $N_b = 2, 3, 4$ ($t=1$, $\Delta\tau = 0.01$, where finite-$\Delta\tau$ Trotter shifts are $\sim 10^{-3}$). (a),(b) Triangular $3\times 3$ ($U_2 = 0$, $2\theta = 128$): kinetic energy $E_{\mathrm{kin}}/L^2$ and $S_{\mathrm{SF}}(\boldsymbol{K})$. (c),(d) Kagome $2\times 2\times 3$: unit-cell double occupancy $\langle \hat N_{\mathrm{dbl}}\rangle/L^2 = L^{-2}\sum_i \langle \hat n_{a,i} \hat n_{b,i}\rangle$ versus $U_1/t$ ($U_2=0$, $2\theta=256$) and $E_{\mathrm{kin}}/L^2$ versus $|U_2|/t$ ($U_1=0$, $2\theta=128$).
>
> Figure 2 benchmarks BPQMC against fixed-sector exact diagonalization (ED) on triangular ($3\times 3$) and kagome ($2\times 2\times 3$) clusters across both $U_1 > 0$ and $U_2 < 0$, establishing quantitative agreement [72]. Because no chemical potential enters Eq. (12), simulations span dilute fillings $n \ll 1$ up to $n > 10^5$ without trace-convergence restrictions.
>
> To diagnose localization, superfluidity, and pair order, we measure $\mathrm{IPR} = N_b^{-2} \sum_i \langle \hat n_{a,i}^2 \rangle$ ($\xi = \mathrm{IPR}^{-1/2}$, internal density $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$, and noise-free estimator [72]), structure factors $S_{\mathrm{SF}}(\boldsymbol{k})$ and $S_{\mathrm{PSF}}(\boldsymbol{k}) = N^{-2}\sum_{ij} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle$, correlation-length ratios $R_{\mathcal{O}}(\boldsymbol{k}) = 1 - S_{\mathcal{O}}(\boldsymbol{k}+\delta\boldsymbol{k})/S_{\mathcal{O}}(\boldsymbol{k})$, and nearest-neighbor clustering $C_{\mathrm{NN}} = N_b^{-2} \sum_{\langle ij\rangle} \langle \hat n_{a,i} \hat n_{a,j} \rangle$.

---

## Triangular-Lattice Phase Diagram and Droplet Scaling

> [!NOTE]
> On the triangular lattice with $t > 0$, the non-interacting band has degenerate minima at the Brillouin-zone corners $\pm\boldsymbol{K}$ ($\varepsilon_{\min} = -3t$). Figure 3 presents the ground-state phase diagram obtained on periodic lattices up to $60\times 60$ sites ($t = 1$). At $U_2 = 0$, the $(U_1, n)$ phase diagram separates into two regimes: a uniform superfluid (SF) at small $U_1$ and a spatially self-bound superfluid droplet phase at large $U_1$. In the SF phase, $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$ as system size $L$ increases, accompanied by condensation at $\pm\boldsymbol{K}$ and a finite $2\boldsymbol{K} = \boldsymbol{K}'$ density-wave harmonic driven by the condensate order parameter [72].
>
> **FIG. 3. Triangular-lattice ground-state phase diagram and droplet scaling.** (a) $U_1$–$n$ phase diagram at $U_2 = 0$ ($L=36$, $2\theta = 32$, $\Delta\tau = 0.01$) via $R_{\mathrm{SF}}(\boldsymbol{K})$. (b) $U_1$–$U_2$ diagram at $n = 2$ ($L=36$). (c) Rescaled droplet diameter $\xi (U_1/t)^{1/6}$ versus $N_{\mathrm{tot}}$ across $L \in \{18,\ldots,60\}$ and $U_1 \in \{5,10,50,100\}$, matching Bogoliubov scaling $N_{\mathrm{tot}}^{1/6}$ (dashed line).
>
> At strong $U_1$, the system undergoes phase separation into a single self-bound superfluid droplet of finite radius $\xi \ll L$ that retains local superfluid coherence inside the droplet while exhibiting zero global long-range order ($R_{\mathrm{SF}}(\boldsymbol{K}) \to 0$). Strikingly, unlike an incompressible classical condensate or continuous-space quantum droplet with fixed saturation density [9, 10], both $\xi$ and the internal droplet density $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$ are independent of lattice size $L$ and obey universal power laws in $N_{\mathrm{tot}}$ and $U_1$.
>
> The origin of this compressible scaling follows directly from Bogoliubov zero-point fluctuations of the relative-density mode $\delta \hat n_i^- = \hat n_{a,i} - \hat n_{b,i}$ at $U_2 = 0$ [72]. For a droplet of area $A \sim \xi^2$ and internal density $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$ in the strong-coupling regime $U_1 n_{\mathrm{eff}} \gg t$, the gapped relative mode acquires dispersion $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4 U_1 n_{\mathrm{eff}})}$, where $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$. Fluctuations cancel the bare uncorrelated cost $U_1 N_{\mathrm{tot}}$ and leave a positive confining zero-point contribution scaling as $\sum_{i \in \mathrm{droplet}} \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi \sqrt{t U_1 N_{\mathrm{tot}}}$, which competes against the kinetic confinement energy $\sim t N_{\mathrm{tot}}/\xi^2$ of the droplet envelope. Minimizing their sum with respect to $\xi$ yields
>
> $$
> \xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
>     \mathrm{IPR} \sim N_{\mathrm{tot}}^{-1/3}, \qquad
>     n_{\mathrm{eff}} \sim N_{\mathrm{tot}}^{2/3}. \tag{13}
> $$
>
> Fitting $\xi \propto N_{\mathrm{tot}}^\alpha U_1^{-\beta}$ directly to converged BPQMC droplet data across $L \in \{18,\ldots,60\}$ and $N_{\mathrm{tot}} \in [10^3, 10^5]$ yields $\alpha = 0.1689 \pm 0.0024$ ($\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.3379 \pm 0.0048}$) at $U_1=50$ ($\Delta\tau=0.001$) and a joint multi-$U_1$ fit $\alpha = 0.1782 \pm 0.0040$ and $\beta = 0.1584 \pm 0.0042$ across $U_1 \in \{5,10,50,100\}$ [Fig. 3(c)], closely tracking the analytical $1/6$ exponents (extended fits appear in SM Sec. V [72]). Attractive $U_2 < 0$ favors high local density, compressing droplets into single-site collapse and shifting the SF boundary downward in $U_1$ [Fig. 3(b)].

---

## Kagome-Lattice Phase Diagram and Flat-Band Collapse

> [!NOTE]
> On the kagome lattice ($N = 3 L^2$ sites) with frustrated hopping $t > 0$, the lowest single-particle band is completely flat ($\varepsilon_{\min} = -2t$) [65]. Because macroscopic kinetic degeneracy destabilizes single-particle Bose-Einstein condensation, two-component bosons at small $U_1$ condense instead as bound pairs at momentum $\boldsymbol{\Gamma}$ into a pair superfluid (PSF) [66, 67], characterized by vanishing single-particle coherence $\langle \hat a_i^\dagger \hat a_j \rangle \to 0$ alongside true long-range pair order $\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle \neq 0$ ($R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$) [Fig. 4(a)]. This phase provides a direct bosonic analogue of fermionic charge-$4e$ superconductivity, where quartic pair condensation survives without quadratic single-particle coherence [68, 71].
>
> **FIG. 4. Kagome-lattice ground-state phase diagram and hexagonal collapse.** (a) $U_1$–$n$ diagram at $U_2 = 0$ ($L = 12$, $2\theta = 1024$, $\Delta\tau = 0.1$) via $C_{\mathrm{NN}}$; dashed contour $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) = 0.5$ separates the pair superfluid (PSF, persisting to high $n$ at $U_1 \le 1$) from hexagonal collapse ($C_{\mathrm{NN}} \approx 1/6$), while hatching ($n \ge 10^3, U_1 \ge 10$) marks local-update sampling stiffness. (b) $U_1$–$U_2$ diagram at $n = 2$ via $\mathrm{IPR}$ (dash-dot contour $\mathrm{IPR} = 0.55$ marks single-site collapse). (c) Radial pair $C_{\mathrm{PSF}}(r)/n^2$ and single-particle $|C_{\mathrm{SF}}(r)|/n$ decay in PSF ($U_1=10^{-3}$) versus hexagonal collapse ($U_1=10$); inset shows the alternating-sign compact localized eigenstate (CLS).
>
> As $U_1$ increases at $U_2 = 0$, the PSF gives way to hexagonal collapse in which all $N_{\mathrm{tot}}$ bosons condense onto the six perimeter sites of a single hexagon with $\mathrm{IPR} \approx 1/6$ and $C_{\mathrm{NN}} \approx 1/6$ [Fig. 4(a),(c)]. At moderate $U_1 \le 1$, uniform PSF remains confirmed up to $n \sim 2\times 10^4$ and $L=48$, whereas the hatched $n \ge 10^3, U_1 \ge 10$ region in Fig. 4(a) reflects local-update autocorrelation stiffness under a fixed step size [72]. The mechanism behind hexagonal collapse lies in the compact localized eigenstates (CLS) of the kagome flat band [65]: a single-particle state supported strictly on one six-site hexagon with alternating signs $(+,-,+,-,+,-)$ experiences complete destructive hopping interference on all adjacent triangles, sitting at the exact band minimum $\varepsilon_{\min} = -2t$ with zero kinetic leakage into the bulk. Condensation into this CLS minimizes kinetic energy while lowering the interaction energy via high local overlap, stabilizing a six-site collapsed state in the macroscopic large-$N_{\mathrm{tot}}$ regime. At small per-flavor boson numbers ($N_b \lesssim 27\text{--}36$ at $U_1 = 20$, i.e., $N_{\mathrm{tot}} \lesssim 54\text{--}72$), a tighter finite-$N_b$ cluster appears at intermediate $U_1$ and vanishes systematically as $L$ and $N_{\mathrm{tot}}$ grow [72]. Finally, adding attractive total-density interactions $U_2 < 0$ breaks the hexagonal kinetic-interaction balance once $|U_2| N_{\mathrm{tot}}$ overcomes the flat-band kinetic scale, driving a sharp transition from hexagonal collapse ($\mathrm{IPR} \approx 1/6$) to single-site collapse ($\mathrm{IPR} \approx 1$) [Fig. 4(b)].

---

## Concluding Remarks

> [!NOTE]
> We have formulated a sign-problem-free bosonic projector QMC framework combining fixed-particle-number projection with rank-1 and rank-2 product trial states. Eliminating grand-canonical chemical-potential bounds and cutting the per-sweep scaling from $O(N_{\tau} N^{3})$ to $O(N_{\tau} N^{2})$ enables unbiased ground-state simulations on lattices exceeding $3\times 10^3$ sites and $10^6$ particles. Our proof that time-reversal symmetry with $\Theta^{2}=+I$ protects non-negative weights for both rank-1 overlaps (even $N_b$) and general rank-2 bosonic permanents clarifies the algebraic distinction between bosonic permanents and fermionic Kramers determinants. Applied to two-flavor frustrated Bose-Hubbard models, BPQMC reveals compressible critical superfluid droplets on the triangular lattice and flat-band hexagonal collapse competing with charge-$4e$-like pair superfluidity on the kagome lattice. Global or hybrid updates at extreme $N_b$ and rank-2 extensions with explicit cross-flavor hopping remain natural future directions.

---

## Acknowledgments

> [!NOTE]
> We thank Lei Wang for helpful discussions. Y.-K.Y. and Z.-X.L. are supported by the National Natural Science Foundation of China under Grant Nos. 12347107 and 12474146, and Beijing Natural Science Foundation under Grant No. JR25007. Z.-X.L. is supported by the New Cornerstone Investigator Program. The core ideas of this work were conceived by the authors, who used Anthropic's Claude 4 series (Claude Opus 4.1), OpenAI's GPT-5 through GPT-6.1 models (including GPT-5-Codex, GPT-5.1-Codex-Max, GPT-5.4, and GPT-6.1 Sol), and Google's Gemini Neon model to assist with discussions, mathematical derivations, code development, and manuscript preparation. The authors understand and have independently verified all derivations, codes, numerical results, and text, and take full responsibility for the entire work.

---

## Data availability

> [!NOTE]
> The processed phase-diagram datasets, exact-diagonalization checks, and plotting scripts are available in the BPQMC-paper repository and Ref. [73].

---

## Code availability

> [!NOTE]
> The BPQMC Fortran/MPI solver is available under the MIT license in Ref. [73].
