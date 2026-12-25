# Supplemental Material: Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`SM.tex`](../SM.tex). Canonical edits are applied to `SM.tex` and refreshed via `scripts/sync-review.py`.*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Baseline:** `review-r4` (`4b3764e`) — Clean baseline — zero diff highlights.

---

## Review Map

- I. Details of the Bosonic Projector Quantum Monte Carlo Method
  - I.A. Hubbard-Stratonovich decoupling and symmetric Trotter decomposition
  - I.B. Condensate closure and configuration weight
  - I.C. Equal-time correlations and fast vector updates
  - I.D. Comparison with exact diagonalization
- II. Time-Reversal Symmetry Criterion and Multi-Orbital Structure of Bosonic Permanents
  - II.A. Time-reversal-paired permanent positivity
  - II.B. Multi-orbital trial states and sign-problem-free parameter domain
  - II.C. Unified comparison of sign-problem-free auxiliary-field quantum Monte Carlo methods
- III. More Details for the Triangular-Lattice Bose-Hubbard Model
  - III.A. Superfluid correlations and thermodynamic-limit stability of the uniform phase
  - III.B. Mechanism of fluctuation-bound compressible superfluid droplets
  - III.C. Finite-size crossover and effect of total-density attraction
- IV. More Details for the Kagome-Lattice Bose-Hubbard Model
  - IV.A. Mechanism and thermodynamic-limit scaling of pair superfluidity
  - IV.B. Flat-band hexagonal collapse and attractive single-site collapse
- V. Representative Frustrated Quantum Models Unlocked by BPQMC
  - V.A. Plaquette ring-exchange models and the two-dimensional Bose-metal controversy
  - V.B. Symmetry-protected bosonic integer quantum Hall matter and spin-orbit-coupled topological transitions
  - V.C. Long-range dipolar atomic bilayers and moir\'e excitonic condensates
  - V.D. Correlated pair hopping and frustrated antiferromagnetic pseudospin XY magnets
  - V.E. Three-dimensional frustrated pyrochlore and hyperkagome flat-band matter

---

## I. Details of the Bosonic Projector Quantum Monte Carlo Method

### I.A. Hubbard-Stratonovich decoupling and symmetric Trotter decomposition

In zero-temperature projector quantum Monte Carlo (PQMC), ground-state expectation values of an interacting bosonic Hamiltonian $\hat H$ are obtained by propagating a fixed-particle-number trial state $|\Phi_T\rangle$ along imaginary time,

$$
\langle \hat O \rangle = \lim_{\theta \to \infty} \frac{\langle \Phi_T | e^{-\theta \hat H} \hat O e^{-\theta \hat H} | \Phi_T \rangle}{\langle \Phi_T | e^{-2\theta \hat H} | \Phi_T \rangle}, \tag{S1}
$$

whenever $|\Phi_T\rangle$ has nonzero overlap with the true ground state. For two bosonic flavors $\hat a_i$ and $\hat b_i$ on a lattice of $N$ sites ($N = L^2$ on the triangular lattice and $N = 3L^2$ on the kagome lattice) with balanced populations $N_a = N_b$ ($N_{\mathrm{tot}} = 2N_b$, filling $n = N_{\mathrm{tot}}/N$), the Hamiltonian of Eq. (4) separates into hopping and onsite interaction parts,

$$
\hat H = \hat H_0 + \hat H_{\mathrm{int}}, \qquad
    \hat H_0 = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right), \qquad
    \hat H_{\mathrm{int}} = U_1 \sum_{i=1}^{N} \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_{i=1}^{N} \left(\hat n_{a,i} + \hat n_{b,i}\right)^2, \tag{S2}
$$

with frustrated nearest-neighbor hopping $t > 0$, repulsive relative-density coupling $U_1 \ge 0$, and attractive total-density coupling $U_2 \le 0$.

Dividing the total projection length $2\theta = N_\tau \Delta\tau$ into $N_\tau$ slices of step $\Delta\tau$, we factorize each slice symmetrically as $e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0} = e^{-\Delta\tau \hat H} + O(\Delta\tau^3)$, which cancels second-order commutator errors and yields a global discretization accuracy of $O(\Delta\tau^2)$ [71, 97, 104, 162]. Because all local density operators $\hat n_{a,i}$ and $\hat n_{b,i}$ commute mutually, each interaction slice factorizes over sites and channels. Applying the Gaussian Hubbard-Stratonovich (HS) identity $\int \frac{\mathrm{d}\phi}{\sqrt{2\pi}} e^{-\frac{1}{2}\phi^2 + \alpha_\gamma \phi \hat O_\gamma} = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2}$ [65, 66] decouples the two quartic terms into fluctuating one-body potentials:

$$
e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2}
    = \int \frac{\mathrm{d}\phi_{1,i\ell}}{\sqrt{2\pi}}\,
       e^{-\frac{1}{2}\phi_{1,i\ell}^2 + \mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}(\hat n_{a,i} - \hat n_{b,i})}
       \qquad (U_1 \ge 0), \tag{S3}
$$

$$
e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2}
    = \int \frac{\mathrm{d}\phi_{2,i\ell}}{\sqrt{2\pi}}\,
       e^{-\frac{1}{2}\phi_{2,i\ell}^2 + \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}(\hat n_{a,i} + \hat n_{b,i})}
       \qquad (U_2 \le 0). \tag{S4}
$$

Working at fixed particle number ensures that every configuration overlap is a finite-degree polynomial of single-particle matrix elements, so both Gaussian integrals converge unconditionally across all auxiliary fields without grand-canonical chemical-potential bounds. Repulsive $U_1 \ge 0$ generates opposite imaginary potentials on flavors $a$ and $b$, while attractive $U_2 \le 0$ generates a common real potential on both flavors. Writing the real symmetric hopping matrix $T_{ij} = \Delta\tau t$ on nearest-neighbor bonds and the diagonal onsite potential matrix $V_{ii}(\phi_\ell) = -\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell} - \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}$ on flavor $a$, the single-slice matrices for the two flavors form a complex-conjugate pair,

$$
\mathcal{B}_{a,\ell}(\phi_\ell) = e^{-\frac{1}{2}T} e^{-V(\phi_\ell)} e^{-\frac{1}{2}T}, \qquad
    \mathcal{B}_{b,\ell}(\phi_\ell) = e^{-\frac{1}{2}T} e^{-V^*(\phi_\ell)} e^{-\frac{1}{2}T} = \mathcal{B}_{a,\ell}(\phi_\ell)^*, \tag{S5}
$$

so the full single-particle propagators satisfy $\mathcal{B}_b(\tau_2,\tau_1) = \mathcal{B}_a(\tau_2,\tau_1)^*$.

### I.B. Condensate closure and configuration weight

To see why a condensate trial state eliminates exponential permanent evaluation [99–102, 106], consider $N_b$ bosons occupying a single orbital vector $P = (P_1, \ldots, P_N)^{\mathsf{T}} \in \mathbb{C}^N$,

$$
|\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle,
    \qquad \hat{\boldsymbol{a}}^\dagger P \equiv \sum_{i=1}^N \hat a_i^\dagger P_i. \tag{S6}
$$

Because $[P_L^\dagger \hat{\boldsymbol{a}}, \hat{\boldsymbol{a}}^\dagger P_R] = P_L^\dagger P_R$, contracting all $N_b$ operators in $\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle$ produces $N_b!$ identical terms equal to $(P_L^\dagger P_R)^{N_b}$, canceling the $1/N_b!$ normalization factor and giving

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \left(P_L^\dagger P_R\right)^{N_b}. \tag{S7}
$$

Under any one-body operator $\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}$, the commutator $[\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}, \hat{\boldsymbol{a}}^\dagger] = \hat{\boldsymbol{a}}^\dagger M$ implies $e^{-\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger = \hat{\boldsymbol{a}}^\dagger e^{-M} e^{-\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}}$. Pulling the exponential past all $N_b$ creation operators onto the vacuum $|0\rangle$ shows that one-body propagation maps a condensate directly onto another condensate:

$$
e^{-\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
    = |\Phi_T^{(1)}(e^{-M} P)\rangle. \tag{S8}
$$

Iterating Eq. (S8) across all slices evolves the ket and bra at imaginary time $\tau$ into condensates defined by the propagated single-particle vectors $P_R(\tau) = \mathcal{B}(\tau,0)P$ and $P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau)$. Substituting these vectors into Eq. (S7) yields Eq. (1) of the main text, $\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle = [P_L^\dagger(\tau) P_R(\tau)]^{N_b} = [P^\dagger \mathcal{B}(2\theta,0) P]^{N_b}$. For the flavor-exchange-paired product state $|\Phi_T(P)\rangle$ of Eq. (2) with $\mathcal{B}_b = \mathcal{B}_a^*$, the configuration overlap factorizes into $|P^\dagger \mathcal{B}_a(2\theta,0)P|^{2N_b} \ge 0$. When cross-flavor hopping is present, one may alternatively propagate a total-number condensate $|\tilde\Phi_T(P)\rangle = [(2N_b)!]^{-1/2}(\hat{\boldsymbol{a}}^\dagger P + \hat{\boldsymbol{b}}^\dagger P^*)^{2N_b}|0\rangle$ as a single $2N$-component vector.

### I.C. Equal-time correlations and fast vector updates

At a fixed auxiliary-field configuration $\phi$, acting with $\hat a_i$ on $|\Phi_T^{(1)}(P_R, N_b)\rangle$ brings down $\sqrt{N_b}\,[P_R]_i$ and reduces the boson count by one. Taking the overlap with $\langle \Phi_T^{(1)}(P_L, N_b)| \hat a_j^\dagger$ via Eq. (S7) immediately gives the single-configuration normal-ordered Green's function $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi$ as an outer product of the two propagated vectors:

$$
\overline{G}_{ij}(\tau)
    = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)}. \tag{S9}
$$

Repeating the same ladder reduction $n$ times ($n \le N_b$) evaluates any normal-ordered $n$-body correlation in closed form,

$$
\langle \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} \rangle_\phi
    = \frac{N_b(N_b-1)\cdots(N_b-n+1)}{N_b^n}\, \overline{G}_{j_1 i_1} \cdots \overline{G}_{j_n i_n}, \tag{S10}
$$

so that intra-flavor density correlations evaluate to $\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi = \frac{N_b - 1}{N_b} \overline{G}_{ii} \overline{G}_{jj} + \delta_{ij} \overline{G}_{ii}$, while for two conjugate flavors $\langle \hat n_{a,i} \hat n_{b,j} \rangle_\phi = \overline{G}_{ii} \overline{G}_{jj}^*$ and pair correlations simplify to $\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle_\phi = |\overline{G}_{ji}|^2$.

This vector structure also eliminates matrix inversions from Monte Carlo updates. Changing an onsite field at site $i$ and slice $\tau$ multiplies the local potential factor by $1 + \Delta_i$ ($\Delta_i = e^{-(h_i'-h_i)} - 1$), yielding the exact single-particle overlap ratio in $O(1)$ scalar arithmetic:

$$
r_b = 1 + \frac{\Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau), \tag{S11}
$$

with many-boson weight ratio $|r_b|^{2N_b}$ for two conjugate flavors (and $r_b^{(ij)} = 1 + (\Delta_i \overline{G}_{ii} + \Delta_j \overline{G}_{jj})/N_b$ for simultaneous two-site updates). Accepting a move updates only one vector component $[P_R(\tau)]_i$ and the scalar inner product $P_L^\dagger P_R$. Advancing $P_R$ and $P_L^\dagger$ across all $N_\tau$ slices requires only matrix-vector products at $O(N_\tau N^2)$ sweep complexity (or $O(N_\tau N)$ for sparse hopping). Rescaling $P_R(\tau)$ and $P_L^\dagger(\tau)$ to unit norm every few slices prevents exponential overflow while canceling out of Eqs. (S9) and (S11), keeping simulations numerically stable across large boson numbers without matrix orthogonalizations [71, 97, 98, 161, 163].

### I.D. Comparison with exact diagonalization

Figure S1 benchmarks BPQMC against fixed-sector exact diagonalization (ED) computed with QuSpin [161, 164] on periodic $3\times 3$ triangular and $2\times 2\times 3$ kagome clusters across both the repulsive relative-density channel ($U_1 > 0, U_2 = 0$) and the attractive total-density channel ($U_2 < 0, U_1 = 0$). Starting from uniform trial orbitals $P_i = 1/\sqrt{N}$, we measure the kinetic energy $E_{\mathrm{kin}} = t \sum_{\langle ij\rangle}\langle \hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\rangle$, total double occupancy $\langle \hat N_{\mathrm{dbl}}\rangle = \sum_i \langle \hat n_{a,i}\hat n_{b,i}\rangle$, and superfluid structure factor $S_{\mathrm{SF}}(\boldsymbol{K})$. Across all tested particle numbers and interaction strengths, BPQMC agrees quantitatively with exact ground-state results within statistical uncertainties estimated from coarse-grained bin blocking.

> **FIG. S1. Exact-diagonalization validation of BPQMC.** Open-symbol BPQMC results with standard-error bars match solid-line QuSpin exact-diagonalization curves for per-flavor boson numbers $N_b = 2, 3,$ and $4$ ($t = 1$). (a),(b) Triangular $3\times 3$ cluster at $U_2 = 0$: kinetic energy per unit cell $E_{\mathrm{kin}}/L^2$ and superfluid structure factor $S_{\mathrm{SF}}(\boldsymbol{K})$ versus $U_1/t$. (c),(d) Kagome $2\times 2\times 3$ cluster: unit-cell double occupancy $\langle \hat N_{\mathrm{dbl}}\rangle/L^2$ versus $U_1/t$ ($U_2 = 0$) and $E_{\mathrm{kin}}/L^2$ versus $|U_2|/t$ ($U_1 = 0$).

---

## II. Time-Reversal Symmetry Criterion and Multi-Orbital Structure of Bosonic Permanents

### II.A. Time-reversal-paired permanent positivity

Let $\Theta = U\mathcal{K}$ ($U^\dagger U = I$) be an antiunitary time-reversal operator satisfying $\langle \Theta\phi | \Theta\psi \rangle = \langle \phi | \psi \rangle^*$. When every HS-decoupled slice commutes with $\Theta$, the full single-particle propagator $\mathcal{B} \equiv \mathcal{B}(2\theta,0)$ also commutes with $\Theta$, giving

$$
\langle \Theta\phi | \mathcal{B} | \Theta\psi \rangle = \langle \phi | \mathcal{B} | \psi \rangle^*. \tag{S12}
$$

Consider the time-reversal-paired trial state $|\Phi_T(P)\rangle = \mathcal{N}(\hat{\boldsymbol{\psi}}^\dagger P_1)^{N_b}(\hat{\boldsymbol{\psi}}^\dagger P_2)^{N_b}|0\rangle$ of Eq. (2), with $P_1 \equiv P$, $P_2 \equiv \Theta P$, and real normalization $\mathcal{N} > 0$. Contracting all $2N_b$ bosons expresses the configuration overlap under a general multi-mode propagator $\hat U(2\theta,0)$ commuting with $\Theta$ ($\Theta^2 = \pm I$) as the permanent [99, 101, 106] of a $2N_b \times 2N_b$ block matrix formed by the single-particle amplitudes $M_{\sigma\sigma'} \equiv P_\sigma^\dagger \mathcal{B} P_{\sigma'}$ ($\sigma, \sigma' = 1, 2$):

$$
\langle \Phi_T(P) | \hat U(2\theta,0) | \Phi_T(P) \rangle
    = \mathcal{N}^2 \operatorname{per}\begin{pmatrix} M_{11} J_{N_b} & M_{12} J_{N_b} \\ M_{21} J_{N_b} & M_{22} J_{N_b} \end{pmatrix}, \tag{S13}
$$

where $J_{N_b}$ is the $N_b \times N_b$ all-ones matrix. Using $\Theta P_1 = P_2$ and $\Theta P_2 = \pm P_1$ (for $\Theta^2 = \pm I$) in Eq. (S12) gives

$$
M_{22} = \langle \Theta P_1 | \mathcal{B} | \Theta P_1 \rangle = M_{11}^*, \qquad
    M_{12}^* = \langle \Theta P_1 | \mathcal{B} | \Theta P_2 \rangle = \pm \langle P_2 | \mathcal{B} | P_1 \rangle = \pm M_{21}. \tag{S14}
$$

Each permutation in Eq. (S13) maps $k$ upper rows ($0 \le k \le N_b$) into the right column block and $k$ lower rows into the left column block, with $\binom{N_b}{k}^2$ block-crossing selections and $(N_b!)^2$ identical within-block orderings. Writing $\alpha = M_{11}$ and $\beta = M_{12}$, Eq. (S14) yields

$$
\begin{aligned}
    \langle \Phi_T(P) | \hat U(2\theta,0) | \Phi_T(P) \rangle
    &= \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 (M_{11} M_{22})^{N_b - k} (M_{12} M_{21})^k \\
    &= \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 (\pm 1)^k |\alpha|^{2(N_b - k)} |\beta|^{2k}.
\end{aligned} \tag{S15}
$$

When $\Theta^2 = +I$, every term in Eq. (S15) is non-negative for all $N_b \ge 1$, proving Theorem 1. In particular, when $P$ is itself $\Theta$-invariant ($\Theta P = P$), $|\Phi_T(P)\rangle = \mathcal{N}(\hat{\boldsymbol{\psi}}^\dagger P)^{2N_b}|0\rangle$ becomes a single-orbital condensate of even total boson number $2N_b$; in this limit $\alpha = \beta = P^\dagger \mathcal{B} P \in \mathbb{R}$ and $\sum_{k=0}^{N_b}\binom{N_b}{k}^2 = \binom{2N_b}{N_b}$, recovering $[P^\dagger \mathcal{B} P]^{2N_b} \ge 0$ directly from Eq. (S15). Equivalently, decomposing any orbital into $\Theta$-real components $P = u + \mathrm{i}v$ and $\Theta P = u - \mathrm{i}v$ ($\Theta u = u, \Theta v = v$) rewrites the pair creation operator as $(\hat{\boldsymbol{\psi}}^\dagger P)(\hat{\boldsymbol{\psi}}^\dagger \Theta P) = (\hat{\boldsymbol{\psi}}^\dagger u)^2 + (\hat{\boldsymbol{\psi}}^\dagger v)^2$, showing that two-orbital pairing and even-number single-orbital condensation ($v = 0$) share the exact same algebraic origin.

### II.B. Multi-orbital trial states and sign-problem-free parameter domain

We next examine general multi-orbital trial states occupying $M$ distinct orbitals, such as fragmented condensates or site-localized Mott Fock states, which separate into two symmetry regimes:

1. *Partner-decoupled time-reversal symmetry ($\mathcal{B} = \mathcal{B}_a \oplus \mathcal{B}_a^*$):* Whenever $\Theta$ exchanges two bosonic sectors without single-particle cross-sector hopping [as in the two-flavor Bose-Hubbard Hamiltonian of Eq. (4) and general density-coupled two-component models], the many-body propagator factorizes as $\hat U(2\theta,0) = \hat U_a(2\theta,0) \otimes \hat U_b(2\theta,0)$ with $\hat U_b = \hat\Theta \hat U_a \hat\Theta^{-1}$. Consequently, for any $N_b$-boson trial wave function $|\Psi\rangle_a$—including an $M$-orbital product state $\prod_{m=1}^{M}(\hat{\boldsymbol{a}}^\dagger P_m)^{n_m}|0\rangle$, a Mott Fock state, or a correlated superposition—pairing $|\Psi\rangle_a$ with its time-reversal conjugate $|\Psi^*\rangle_b = \hat\Theta|\Psi\rangle_a$ yields

   $$
   \left({}_a\langle\Psi| \otimes {}_b\langle\Psi^*|\right) \hat U(2\theta,0) \left(|\Psi\rangle_a \otimes |\Psi^*\rangle_b\right)
           = \bigl|\langle \Psi | \hat U_a(2\theta,0) | \Psi \rangle\bigr|^2 \ge 0. \tag{S16}
   $$

   Positivity therefore holds for arbitrary orbital number $M$. Taking a single condensate orbital ($M = 1$) collapses the $M$-orbital permanent onto $O(N_\tau N^2)$ vector propagation via condensate closure, while compact multi-condensate superpositions ($M \ll N_b$) remain sign-problem-free. (Similarly, for imaginary-time-reflection-symmetric Hermitian channels where $\hat U(2\theta,0) = \hat L^\dagger \hat L$, the overlap $\|\hat L|\Phi_T\rangle\|^2 \ge 0$ is non-negative for arbitrary multi-orbital trial states.)

2. *General mode-mixing $\Theta^2 = +I$ propagators:* When cross-partner single-particle terms mix all modes while commuting with $\Theta$ ($\Theta^2 = +I$), $\mathcal{B}$ becomes a general real invertible propagation matrix $\tilde{\mathcal{B}}$ in a $\Theta$-invariant basis ($\Theta |e_\mu\rangle = |e_\mu\rangle$). In fermionic PQMC under $\Theta^2 = -I$, multiplicativity of the determinant permits stacking any number $2M$ of Kramers-paired orbitals while preserving $\det[P^\dagger \mathcal{B} P] \ge 0$ [71, 74]. The bosonic permanent is non-multiplicative [99, 106]: occupying two orthogonal $\Theta$-invariant orbitals $u$ and $v$ at even boson numbers, $|\Phi_T\rangle \propto (\hat{\boldsymbol{\psi}}^\dagger u)^2 (\hat{\boldsymbol{\psi}}^\dagger v)^2 |0\rangle$, under a real $\mathrm{SO}(2)$ mode rotation $\tilde{\mathcal{B}} = \frac{1}{\sqrt{2}}\left(\begin{smallmatrix} 1 & 1 \\ -1 & 1 \end{smallmatrix}\right)$ gives

   $$
   \operatorname{per}\begin{pmatrix} \tilde{\mathcal{B}}_{uu} J_2 & \tilde{\mathcal{B}}_{uv} J_2 \\ \tilde{\mathcal{B}}_{vu} J_2 & \tilde{\mathcal{B}}_{vv} J_2 \end{pmatrix}
           = 4\left(\tilde{\mathcal{B}}_{uu}^2 \tilde{\mathcal{B}}_{vv}^2 + 4\tilde{\mathcal{B}}_{uu}\tilde{\mathcal{B}}_{vv}\tilde{\mathcal{B}}_{uv}\tilde{\mathcal{B}}_{vu} + \tilde{\mathcal{B}}_{uv}^2 \tilde{\mathcal{B}}_{vu}^2\right) = -2 < 0. \tag{S17}
   $$

   Equation (2) thus defines the maximal universal sign-problem-free trial manifold protected solely by $\Theta^2 = +I$ under general mode-mixing propagators.

Applying Theorem 1 to the two-flavor Bose-Hubbard Hamiltonian of Eq. (4) also delineates its sign-free coupling domain across the $(U_1, U_2)$ plane. For $(U_1 \ge 0, U_2 \le 0)$, flavor-exchange time-reversal symmetry $\Theta = \sigma_x \mathcal{K}$ ($\Theta^2 = +I$) guarantees non-negative weights for all $N_b \ge 1$. In the doubly attractive quadrant $(U_1 \le 0, U_2 \le 0)$, both HS fields in Eqs. (S3) and (S4) become real and preserve $\Theta = \mathcal{K}$ ($\Theta^2 = +I$), yielding non-negative weights $[P^{\mathsf{T}}\mathcal{B}_a P]^{N_a}[P^{\mathsf{T}}\mathcal{B}_b P]^{N_b} \ge 0$ for any real orbital $P$ at even $N_a, N_b$ (where the ground state collapses onto a single site). For $U_2 > 0$ (with either sign of $U_1$), however, no number-conserving $\Theta^2 = +I$ decoupling exists: direct total-density decoupling introduces an imaginary scalar potential $\mathrm{i}\phi_2 I_2$ that breaks all antiunitary symmetries, whereas rewriting $(\hat n_{a,i}+\hat n_{b,i})^2 = \sum_{\alpha=x,y,z}(\hat\psi_i^\dagger \sigma_\alpha \hat\psi_i)^2 - 2(\hat n_{a,i}+\hat n_{b,i})$ requires at least two repulsive imaginary Pauli fields ($\mathrm{i}\phi_x\sigma_x + \mathrm{i}\phi_y\sigma_y$), which commute only with $\Theta = \mathrm{i}\sigma_y\mathcal{K}$ ($\Theta^2 = -I$) because the space of $\Theta$-odd $2\times 2$ Hermitian matrices under any $\Theta^2 = +I$ operator is one-dimensional.

### II.C. Unified comparison of sign-problem-free auxiliary-field quantum Monte Carlo methods

To place fixed-number BPQMC in a broader methodological perspective, it is illuminating to compare all four quadrants of sign-problem-free auxiliary-field quantum Monte Carlo spanned by quantum statistics (fermions versus bosons) and statistical ensemble (finite-temperature grand-canonical trace versus zero-temperature fixed-particle-number projection), as summarized in Table S1.

In fermionic systems, Pauli exclusion restricts mode occupations to $0$ and $1$, shaping both finite-temperature and zero-temperature formulations:

1. *Finite-temperature fermionic AFQMC:* Evaluating the grand-canonical trace $\operatorname{Tr} e^{-\beta(\hat H - \mu\hat N)}$ over all fermionic Fock states yields the determinant $\det[I + \mathcal{B}(\beta,0)]$ (or a Majorana Pfaffian in paired bases), which is finite for all chemical potentials and auxiliary fields and updates at $O(N_\tau N^3)$ sweep cost [67, 68, 70, 71]. Because fermionic determinants and Pfaffians can cross zero as auxiliary fields vary, general Majorana-representation symmetry analysis shows that sign-problem-free weights require at least two pairwise anticommuting Majorana TRSs—selecting the Kramers class $\{-,-\}$ (where $\Theta_1\Theta_2$ generates $\mathrm{U}(1)$ particle-number conservation, reducing to single-TRS $\Theta^2 = -I$ Kramers pairing [74]) and the Majorana class $\{+,-\}$ [77, 79, 81], further enriched by split-orthogonal, Majorana reflection-positivity, contraction-semigroup, and Pfaffian structures [78, 80, 85, 86].
2. *Zero-temperature fermionic PQMC:* Projecting an $N_f$-fermion Slater determinant $|\Phi_T\rangle = \prod_{m=1}^{N_f}(\hat{\boldsymbol{c}}^\dagger P_m)|0\rangle$ ($P \in \mathbb{C}^{N\times N_f}$) yields the $N_f \times N_f$ overlap determinant $\det[P^\dagger \mathcal{B}(2\theta,0)P]$ (or a Majorana Pfaffian overlap for paired trial states) [71, 77, 97, 98]. Because Pauli exclusion requires $N_f$ orthogonal orbitals, propagation and QR/SVD stabilization scale cubically as $O(N_\tau N N_f^2)$ at finite filling ($N_f \propto N$). Sign-problem-free projection obeys the same Kramers $\{-,-\}$ and Majorana $\{+,-\}$ symmetry classes (plus reflection positivity and split-orthogonal positivity) [74, 77–80]; in the $\mathrm{U}(1)$-conserving Kramers class ($\Theta^2 = -I$), pairing occupied columns as $(P_m, \Theta P_m)$ ensures $\det[P^\dagger \mathcal{B} P] \ge 0$, with antisymmetric exchange canceling $-\beta^*$ to give $|\alpha|^2 + |\beta|^2 \ge 0$ for a single pair.

Together, finite-temperature fermionic AFQMC and zero-temperature fermionic PQMC have served for four decades as flagship unbiased methods across correlated electron physics, resolving pseudogap and strange-metal thermodynamics, two-dimensional Hubbard ground-state benchmarks, Dirac and deconfined quantum critical points, $\mathrm{SU}(2N)$ quantum magnetism, metallic antiferromagnetic and nematic criticality, and unconventional pairing in two dimensions [70–72, 74, 75, 77–79, 81–84, 163, 165–169].

In bosonic systems, unrestricted mode occupations ($0, 1, 2, \ldots$) alter both the analytic convergence of thermal traces and the algebraic symmetry required for ground-state projection:

1. *Finite-temperature grand-canonical BAFQMC:* Summing unbounded bosonic occupations in $\operatorname{Tr} e^{-\beta(\hat H - \mu\hat N)}$ produces a geometric series per mode and evaluates to the inverse determinant $[\det(I - \mathcal{B}(\beta,0))]^{-1}$ at $O(N_\tau N^3)$ sweep cost, provided every configuration satisfies the spectral trace-convergence condition $\rho(\mathcal{B}) < 1$ (which bounds the chemical potential below the noninteracting band bottom and requires repulsive/bounded channels) [95, 96, 103, 104]. Inside this convergent domain $\det(I - \mathcal{B})$ never vanishes, so *either* antiunitary time-reversal class $\Theta^2 = +I$ or $\Theta^2 = -I$ (as well as bosonic reflection positivity) pairs complex eigenvalues into $|1 - \lambda|^2 > 0$ while keeping real eigenvalues below unity, guaranteeing strictly positive thermal weights even on frustrated lattices [95].

2. *Zero-temperature fixed-number BPQMC (this work):* Projecting directly in a fixed particle-number sector replaces infinite geometric series with finite-degree polynomials of single-particle amplitudes, removing all chemical-potential and trace-convergence bounds across arbitrary boson densities and attractive or repulsive channels. Moreover, because bosons are free of Pauli exclusion, all $N_b$ bosons per flavor can condense into one trial orbital vector, closing algebraically under one-body evolution without orthogonal matrix factorizations or inversions and reducing the sweep cost from $O(N_\tau N^3)$ to $O(N_\tau N^2)$ (with $O(1)$ local updates). At the same time, symmetric bosonic exchange replaces determinants with permanents, reversing the required time-reversal class from $\Theta^2 = -I$ to $\Theta^2 = +I$. Indeed, under $\Theta^2 = -I$, antiunitarity forces $\langle P | \Theta P \rangle = \langle \Theta(\Theta P) | \Theta^2 P \rangle = -\langle P | \Theta P \rangle = 0$ (ruling out $\Theta$-invariant single-orbital condensates) and sets $M_{21} = -\beta^*$ in a paired state, directly contrasting the $N_b = 1$ fermionic determinant and bosonic permanent:

   $$
   \det\begin{pmatrix} \alpha & \beta \\ -\beta^* & \alpha^* \end{pmatrix} = |\alpha|^2 + |\beta|^2 \ge 0, \qquad
           \operatorname{per}\begin{pmatrix} \alpha & \beta \\ -\beta^* & \alpha^* \end{pmatrix} = |\alpha|^2 - |\beta|^2. \tag{S18}
   $$

   Whereas fermionic antisymmetry requires $\Theta^2 = -I$ to cancel $-\beta^*$, bosonic symmetry adds exchange paths directly and therefore requires $\Theta^2 = +I$ ($M_{21} = +\beta^*$) so cross-orbital transitions enter constructively as $|\alpha|^2 + |\beta|^2 \ge 0$ [Eq. (S15)].

> **TABLE.** Unified comparison of the four sign-problem-free auxiliary-field quantum Monte Carlo formulations across quantum statistics and ensembles. For fermions, $\{\pm,\pm\}$ denotes pairwise anticommuting Majorana TRS classes [79, 81], where $\{-,-\}$ reduces to $\Theta^2 = -I$ when $\mathrm{U}(1)$ particle number is conserved [74]; for bosons, $\{+\}$ and $\{-\}$ denote a single TRS with $\Theta^2 = +I$ or $-I$.

Just as pairing finite-temperature AFQMC with zero-temperature PQMC established a comprehensive unbiased computational foundation for strongly correlated fermions, uniting finite-temperature BAFQMC [95] with fixed-number $O(N_\tau N^2)$ BPQMC completes the bosonic half of auxiliary-field quantum Monte Carlo, opening broad access to frustrated Bose-Hubbard phase diagrams, flat-band and spin-orbit-coupled condensates, self-bound quantum droplets, and bosonic quantum phase transitions in two and higher dimensions.

---

## III. More Details for the Triangular-Lattice Bose-Hubbard Model

### III.A. Superfluid correlations and thermodynamic-limit stability of the uniform phase

On the triangular lattice with frustrated hopping $t > 0$, realized experimentally in shaken and unconventional-orbital optical lattices [10, 19, 20, 31], the single-particle dispersion $\varepsilon_{\boldsymbol{k}} = t |1 + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_1} + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_2}|^2 - 3t$ places the band maximum $+6t$ at $\boldsymbol{\Gamma}$ and reaches degenerate minima $\varepsilon_{\min} = -3t$ at the Brillouin-zone corners $\pm\boldsymbol{K}$ [Fig. S2(a)]. To probe frustrated condensation and its stability as $L \to \infty$, we measure the single-particle superfluid correlation function, structure factor, and dimensionless correlation-length ratio,

$$
C_{\mathrm{SF}}(\boldsymbol{r}) = \frac{1}{N} \sum_{i=1}^{N} \langle \hat a_i^\dagger \hat a_{i+\boldsymbol{r}} + \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \rangle, \qquad
    S_{\mathrm{SF}}(\boldsymbol{k}) = \frac{1}{N^2} \sum_{i,j=1}^{N} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j \rangle, \qquad
    R_{\mathrm{SF}}(\boldsymbol{K}) = 1 - \frac{S_{\mathrm{SF}}(\boldsymbol{K}+\delta\boldsymbol{k})}{S_{\mathrm{SF}}(\boldsymbol{K})}, \tag{S19}
$$

where $\delta\boldsymbol{k}$ is the minimal reciprocal-lattice step away from $\boldsymbol{K}$. In a long-range-ordered $\pm\boldsymbol{K}$ superfluid, $S_{\mathrm{SF}}(\boldsymbol{K})$ remains finite while $S_{\mathrm{SF}}(\boldsymbol{K}+\delta\boldsymbol{k}) \to 0$, driving $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$ as system size grows.

As shown in Fig. S2(b),(c), the weak-$U_1$ uniform superfluid condenses sharply at the six first-Brillouin-zone corners $\pm\boldsymbol{K}$, and extrapolating the long-range correlation $C_{\mathrm{SF}}(L/2)/n$ at the maximal torus distance $r = L/2$ against $1/L$ confirms nearly full condensation ($C_{\mathrm{SF}}(L/2)/n \to 0.99$ and $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$) in the thermodynamic limit. Coherent interference between $\pm\boldsymbol{K}$ condensate amplitudes induces a weak $2\boldsymbol{K} \equiv -\boldsymbol{K}$ density harmonic proportional to the superfluid order, while density-wave and pair correlation ratios decay faster than $R_{\mathrm{SF}}(\boldsymbol{K})$ across the transition, ruling out any intervening supersolid or pair-superfluid phase [4–6, 9].

> **FIG. S2. Triangular-lattice frustrated $\pm\boldsymbol{K}$ dispersion and uniform-superfluid stability ($t=1$).** (a) Single-boson dispersion $\varepsilon(\boldsymbol{k})/t$ ($t > 0$) along $\boldsymbol{\Gamma}\to\boldsymbol{M}\to\boldsymbol{K}\to\boldsymbol{\Gamma}$, reaching degenerate global minima $-3t$ at the Brillouin-zone corners $\pm\boldsymbol{K}$ (inset: first-Brillouin-zone contour map). (b) Momentum-space structure factor $S_{\mathrm{SF}}(\boldsymbol{k})$ in the uniform superfluid ($L=36$, $n=1$, $U_1=0.05$), showing six sharp Bragg peaks at $\pm\boldsymbol{K}$. (c) Thermodynamic-limit $1/L$ extrapolation of the long-range superfluid correlation $C_{\mathrm{SF}}(L/2)/n$ at $n=2$ ($L=12$ to $42$), contrasting persistent uniform superfluid order with vanishing global coherence in the superfluid droplet regime.

### III.B. Mechanism of fluctuation-bound compressible superfluid droplets

To characterize self-bound droplets quantitatively, we measure the inverse participation ratio

$$
\mathrm{IPR} = \frac{1}{N_b^2} \sum_{i=1}^{N} \langle \hat n_{a,i}^2 \rangle, \qquad
    \xi = \mathrm{IPR}^{-1/2}, \qquad
    n_{\mathrm{eff}} = \frac{N_{\mathrm{tot}}}{\xi^2}, \tag{S20}
$$

which directly measures the characteristic linear extent $\xi$ and internal boson density $n_{\mathrm{eff}}$ of a localized state. (At very low boson numbers where the onsite commutator $\sum_i \langle \hat n_{a,i}\rangle/N_b^2 = 1/N_b$ becomes noticeable, subtracting $1/N_b$ isolates the shot-noise-free extent; in dense droplets with $N_{\mathrm{tot}} \ge 10^3$, both definitions agree to better than one percent.) Real-space total-density correlations $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}}\rangle/n^2$ ($\hat n_i = \hat n_{a,i} + \hat n_{b,i}$) in Fig. S3(a) confirm that mass density and the $120^\circ$ superfluid correlations of Fig. 1(c) co-localize within the same circular self-bound core, while comparing six lattice sizes from $L = 30$ to $60$ in Fig. S3(b) demonstrates that $\xi$ depends only on $N_{\mathrm{tot}}$ and $U_1$, remaining completely insensitive to the surrounding lattice size $L$ whenever $\xi \ll L$.

> **FIG. S3. Self-bound structure, lattice-size independence, and compressibility scaling of triangular superfluid droplets ($t=1$).** (a) Real-space 2D total-density correlation $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}}\rangle/n^2$ of a self-bound droplet ($L=36$, $n=32$, $U_1=5$), co-localized with the $120^\circ$ superfluid core of Fig. 1(c). (b) Lattice-size independence of the droplet extent $\xi$ versus $N_{\mathrm{tot}}$ across six system sizes from $L=30$ to $60$ at $U_1=10$ ($U_2=0$), tracking the $N_{\mathrm{tot}}^{1/6}$ Bogoliubov power law (dashed line). (c) Strong-coupling data collapse of the rescaled internal density $n_{\mathrm{eff}}(U_1/t)^{-1/3}$ versus $N_{\mathrm{tot}}$ at $L=21$ ($U_1 = 50$ to $100$), confirming compressible $N_{\mathrm{tot}}^{2/3}$ scaling (dashed line).

The physical origin of self-binding and power-law compressibility follows from Bogoliubov fluctuation theory [11, 107, 112, 121, 128] inside a droplet of area $A \sim \xi^2$ and internal density $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$. Unlike conventional Lee-Huang-Yang droplets in attractive-repulsive Bose mixtures or dipolar gases—where competing mean-field attraction and repulsive fluctuation pressure pin an incompressible saturation density [11, 108–112, 121–123, 126, 128]—binding here arises under purely repulsive relative-density coupling $U_1 > 0$ at $U_2 = 0$. Decomposing excitations around the $\boldsymbol{K}$-point condensate into total-density modes and antisymmetric relative-density modes $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} - \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$, the repulsive interaction $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ governs the relative channel through

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \left[ \left(\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}}\right) \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} + U_1 n_{\mathrm{eff}} \left(\hat d_{\boldsymbol{q}}^\dagger \hat d_{-\boldsymbol{q}}^\dagger + \hat d_{\boldsymbol{q}} \hat d_{-\boldsymbol{q}}\right) + U_1 n_{\mathrm{eff}} \right], \tag{S21}
$$

where $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$ and the constant term $\sum_{\boldsymbol{q}\neq 0} U_1 n_{\mathrm{eff}} \approx U_1 N_{\mathrm{tot}}$ represents the extensive Poisson fluctuation cost of an uncorrelated condensate. Diagonalizing $\hat H_{\mathrm{Bog}}$ via $\hat d_{\boldsymbol{q}} = u_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}} + v_{\boldsymbol{q}} \hat\gamma_{-\boldsymbol{q}}^\dagger$ yields gapped relative-density quasiparticles $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$ and shifts the ground-state energy by $\frac{1}{2}\sum_{\boldsymbol{q}\neq 0}(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}})$. In the strong-coupling regime $U_1 n_{\mathrm{eff}} \gg t \ge \epsilon_{\boldsymbol{q}}$ (with weak relative-mode depletion $U_1 < t n_{\mathrm{eff}}$), expanding for small $\epsilon_{\boldsymbol{q}}/(U_1 n_{\mathrm{eff}})$ gives

$$
\frac{1}{2}\left(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right)
    = -U_1 n_{\mathrm{eff}} + \sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}} - \frac{1}{2}\epsilon_{\boldsymbol{q}} + O\!\left(\frac{\epsilon_{\boldsymbol{q}}^{3/2}}{\sqrt{U_1 n_{\mathrm{eff}}}}\right). \tag{S22}
$$

The leading term $-U_1 n_{\mathrm{eff}}$ cancels the bare Poisson repulsion $U_1 N_{\mathrm{tot}}$ identically, showing how local flavor locking eliminates extensive interaction cost. Summing the subleading zero-point cost $\sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}}$ over all $A \sim \xi^2$ modes inside the droplet yields a positive fluctuation energy $E_{\mathrm{fluct}}(\xi) \sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} = \xi \sqrt{t U_1 N_{\mathrm{tot}}}$ that decreases as the droplet shrinks. Minimizing the sum of this inward confinement and the outward kinetic bending cost $E_{\mathrm{kin}}(\xi) \sim t N_{\mathrm{tot}}/\xi^2$ yields the universal scaling laws $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ and $n_{\mathrm{eff}} \sim (U_1/t)^{1/3} N_{\mathrm{tot}}^{2/3}$ of Eq. (5), confirmed by the collapse in Fig. 1(f) and Fig. S3(c).

### III.C. Finite-size crossover and effect of total-density attraction

Substituting the optimal radius $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ back into $E_{\mathrm{kin}} + E_{\mathrm{fluct}}$ shows that a self-bound droplet carries a subextensive excess energy $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$ above the band bottom $-3t N_{\mathrm{tot}}$, whereas a uniform condensate carries an extensive interaction cost across all $L^2$ sites. At fixed filling $n = N_{\mathrm{tot}}/L^2$, larger systems contain more bosons and therefore favor self-bound droplets at progressively weaker $U_1$, shifting the crossover coupling $U_{1,c}(L)$ systematically downward as $L$ increases from $12$ to $48$ [Fig. 1(e)]—traversing a steeper intermediate-$U_1 n/t$ Bogoliubov crossover on moderate lattices before approaching $U_{1,c}(L)/t \sim n^{-1/2} L^{-1}$ in the asymptotic weak-coupling regime $U_1 n \ll t$ [11, 110, 112]. Finally, adding total-density attraction $U_2 < 0$ introduces a negative interaction energy $\sim -|U_2| N_{\mathrm{tot}}^2 / \xi^2$ sharing the same $1/\xi^2$ scaling as kinetic pressure; once $|U_2| N_{\mathrm{tot}} \gtrsim t$, attraction overwhelms kinetic pressure and compresses the droplet onto a single lattice site ($\xi \to 1$), as demonstrated in Fig. S4.

> **FIG. S4. Attractive-$U_2$ compression of triangular superfluid droplets ($t=1$).** Droplet extent $\xi$ versus total boson number $N_{\mathrm{tot}}$ on an $L=18$ triangular lattice under weak total-density attraction $U_2 = -10^{-3} U_1$, showing rapid compression onto a single lattice site ($\xi \to 1$, dotted line) once $|U_2| N_{\mathrm{tot}} \gtrsim t$.

---

## IV. More Details for the Kagome-Lattice Bose-Hubbard Model

### IV.A. Mechanism and thermodynamic-limit scaling of pair superfluidity

On the kagome lattice with frustrated hopping $t > 0$, the three-sublattice hopping matrix produces two dispersive upper bands above a strictly flat lowest band at $\varepsilon_{\mathrm{flat}} = -2t$ with a quadratic band touching at $\boldsymbol{\Gamma}$ [Fig. S5(a)] [8, 21, 30, 113, 170–173]. Because single bosons in the flat band have vanishing group velocity and macroscopic degeneracy, single-particle superfluidity is fragile against interactions [8, 114, 132–135, 174]. Under repulsive $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$, onsite flavor-balanced pairs $|1_a 1_b\rangle_i = \hat a_i^\dagger \hat b_i^\dagger |0\rangle$ satisfy $(\hat n_{a,i} - \hat n_{b,i})|1_a 1_b\rangle_i = 0$ and incur zero interaction penalty, whereas hopping one boson alone to a neighbor creates two imbalanced sites at intermediate energy cost $\Delta E = 2U_1$. In second-order perturbation theory on a bond $\langle ij\rangle$, virtual hopping of one flavor followed by its partner generates an effective pair-hopping amplitude [115, 116, 131, 174]

$$
t_{\mathrm{pair}}^{\mathrm{eff}} = \frac{t^2}{0 - 2U_1} + \frac{t^2}{0 - 2U_1} = -\frac{t^2}{U_1} < 0. \tag{S23}
$$

Because this effective hopping amplitude is negative, geometric frustration is lifted for composite $ab$ pairs, inverting the three-band kagome spectrum to open a unique dispersive band minimum at zero center-of-mass momentum $\boldsymbol{\Gamma} = \boldsymbol{0}$ [Fig. S5(b)].

> **FIG. S5. Kagome flat-band frustration and pair-channel frustration lifting along $\boldsymbol{\Gamma}\to\boldsymbol{M}\to\boldsymbol{K}\to\boldsymbol{\Gamma}$.** (a) Kagome three-band single-boson dispersion $\varepsilon_n(\boldsymbol{k})/t$ ($t > 0$), featuring an exact flat lowest band at $\varepsilon_{\mathrm{flat}} = -2t$ across the entire Brillouin zone. (b) Effective composite $ab$-pair dispersion $\varepsilon_{\mathrm{pair}}(\boldsymbol{k})/|t_{\mathrm{pair}}^{\mathrm{eff}}|$ generated by virtual co-hopping $t_{\mathrm{pair}}^{\mathrm{eff}} = -t^2/U_1 < 0$, which inverts the kagome spectrum and opens a unique dispersive minimum at $\boldsymbol{\Gamma} = \boldsymbol{0}$.

To diagnose pair condensation without single-boson condensation, we measure the pair correlation function, pair structure factor, and $\boldsymbol{\Gamma}$-point correlation-length ratio,

$$
C_{\mathrm{PSF}}(\boldsymbol{r}) = \frac{1}{N} \sum_{i=1}^{N} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \hat a_{i+\boldsymbol{r}} \rangle, \qquad
    S_{\mathrm{PSF}}(\boldsymbol{k}) = \frac{1}{N^2} \sum_{i,j=1}^{N} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle, \qquad
    R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) = 1 - \frac{S_{\mathrm{PSF}}(\delta\boldsymbol{k})}{S_{\mathrm{PSF}}(\boldsymbol{\Gamma})}. \tag{S24}
$$

Because $S_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ includes the local $i=j$ contribution, combining $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$ with the long-range real-space pair correlation $C_{\mathrm{PSF}}(L/2)/n^2$ provides a stringent test of macroscopic pair superfluidity. Extrapolating against $1/L$ across system sizes up to $L = 48$ ($6912$ sites) in Fig. S6(a) demonstrates that $C_{\mathrm{PSF}}(L/2)/n^2$ converges to a finite thermodynamic-limit condensate density $\approx 0.28$ with $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$, while single-particle correlation $C_{\mathrm{SF}}(r)/n$ shows only short-range anti-phase correlation ($C_{\mathrm{SF}}(a)/n \approx -0.065$ across opposite vertices of one hexagon from flat-band destructive interference) before vanishing cleanly at $r \ge 2a$ and $r = L/2$ [Fig. 2(d)]. Both at $n = 2$ [Fig. 2(e), where the critical coupling extrapolates to a finite value $U_{1,c} \approx 5\times 10^{-3}$] and at dilute filling $n = 1/18$ [Fig. S6(b)], the pair superfluid phase remains well defined as $L$ increases.

> **FIG. S6. Thermodynamic-limit scaling of kagome pair superfluidity ($t=1$).** (a) Extrapolation against $1/L$ inside the pair superfluid ($U_1=10^{-3}$, $n=20$, $L=12$ to $48$), confirming finite long-range pair order $C_{\mathrm{PSF}}(L/2)/n^2 \to 0.28$ and $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$ alongside vanishing single-particle coherence $C_{\mathrm{SF}}(L/2)/n \to 0$. (b) Finite-size scaling of $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ at dilute filling $n = 1/18$ from $L=12$ to $36$.

From a symmetry perspective, this zero-temperature kagome pair superfluid provides a clean bosonic realization of the order-parameter structure underlying charge-$4e$ superconductivity [117–119, 129, 136–140, 175, 176]. Viewing each flavor boson $\hat a_i, \hat b_i$ as a tightly bound charge-$2e$ Cooper pair in two distinct band, valley, or layer channels, single-boson condensation ($\langle \hat a_i \rangle \neq 0$) corresponds to conventional charge-$2e$ superconductivity, whereas condensation of the inter-flavor composite $\langle \hat a_i \hat b_i \rangle \neq 0$ with $\langle \hat a_i \rangle = \langle \hat b_i \rangle = 0$ breaks $\mathrm{U}(1)_a \times \mathrm{U}(1)_b$ while preserving the local $\mathbb{Z}_2$ gauge-like transformation $(\hat a_i, \hat b_i) \mapsto (-\hat a_i, -\hat b_i)$, yielding half-quantum flux periodicity characteristic of a charge-$4e$ condensate. In electronic pair-density-wave and kagome superconductor platforms such as $\mathrm{CsV_3Sb_5}$ ring devices [117, 118, 137, 139, 175, 176], vestigial charge-$4e$ pairing is commonly sought in intermediate finite-temperature windows where thermal phase fluctuations disorder spatial pair-density modulations before destroying composite quartet coherence. Here, exact ground-state projection demonstrates an intrinsic zero-temperature quantum-interference mechanism: macroscopic degeneracy of the frustrated kagome flat band prevents two-operator single-boson phase locking at $T = 0$, while virtual co-hopping endows four-operator $ab$ pairs with coherent unfrustrated dispersion across thousands of kagome sites.

### IV.B. Flat-band hexagonal collapse and attractive single-site collapse

When $U_1$ increases, the system suppresses bulk relative-density zero-point fluctuations across the lattice by condensing all bosons into a single compact localized eigenstate of the flat band [30, 113, 114, 135, 173]. Around one six-site hexagon ($m = 1, \ldots, 6$), the alternating state $|\psi_{\mathrm{hex}}\rangle = \frac{1}{\sqrt{6}} \sum_{m=1}^{6} (-1)^m |m\rangle$ cancels nearest-neighbor hopping $(+1 - 1)/\sqrt{6} = 0$ onto every exterior triangle [Fig. 2(f)] and satisfies $\hat H_0 |\psi_{\mathrm{hex}}\rangle = -2t |\psi_{\mathrm{hex}}\rangle$. Alongside $\mathrm{IPR} = \sum_{m=1}^6 (1/6)^2 = 1/6$, we measure the normalized nearest-neighbor density correlation

$$
C_{\mathrm{NN}} = \frac{1}{N_b^2} \sum_{\langle ij \rangle} \langle \hat n_{a,i} \hat n_{a,j} \rangle, \tag{S25}
$$

which likewise takes the exact geometric value $C_{\mathrm{NN}} = 6(1/6)^2 = 1/6$ on a single hexagon, while vanishing ($C_{\mathrm{NN}} \to 0$) if all bosons collapse onto a single site ($\mathrm{IPR} \to 1$). Furthermore, Fourier transforming a six-site hexagon predicts the parameter-free finite-size decay $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}, L) = 2\pi^2/(3L^2) \approx 6.58\,L^{-2}$, matching our QMC data to three significant digits across $L = 6$ to $36$.

Real-space QMC density correlations in Fig. S7(a) directly visualize this six-site localization. Collapse stops rigidly at six sites when $U_2 = 0$ because one hexagon forms the smallest compact eigenstate of the flat band: compressing the bosons further onto a single site raises the kinetic expectation value from $-2t N_{\mathrm{tot}}$ to $0$, creating an extensive kinetic barrier $+2t N_{\mathrm{tot}}$ that overwhelms subextensive fluctuation gains at any macroscopic particle number. As shown in Fig. S7(b), tighter few-site clusters ($C_{\mathrm{NN}} > 1/6$) appear only at very small boson numbers ($N_b \lesssim 40$, disappearing at fixed filling as $L \to \infty$) before locking onto the flat $C_{\mathrm{NN}} = 1/6$ hexagonal plateau across nearly three orders of magnitude in filling.

> **FIG. S7. Real-space structure and six-site plateau of kagome hexagonal collapse ($t=1$).** (a) Real-space 2D density correlation $\langle \hat n_{a,0}\hat n_{a,\boldsymbol{r}}\rangle$ in hexagonal collapse ($L=12$, $n=2$, $U_1=10$), illuminating the compact six-site hexagons sharing $\boldsymbol{r}=0$. (b) Nearest-neighbor correlation $C_{\mathrm{NN}}$ versus filling $n$ at $L=12$ ($U_1=1, 10,$ and $100$), showing small-$N_b$ clustering relaxing onto the flat $C_{\mathrm{NN}} = 1/6$ hexagonal plateau (dashed line) across nearly three orders of magnitude in density.

Finally, turning on total-density attraction $U_2 < 0$ lowers the single-site interaction energy by $-\frac{5}{6}|U_2| N_{\mathrm{tot}}^2$ relative to a six-site hexagon, overcoming the $+2t N_{\mathrm{tot}}$ kinetic barrier once $|U_2| N_{\mathrm{tot}} \gtrsim \frac{12}{5}t$. Attractive $U_2$ thus narrows the pair-superfluid regime [Fig. S8(a)] and drives a sharp transition from hexagonal collapse ($\mathrm{IPR} = C_{\mathrm{NN}} = 1/6$) to single-site collapse ($\mathrm{IPR} \to 1$, $C_{\mathrm{NN}} \to 0$) [Fig. S8(b)].

> **FIG. S8. Transition from kagome hexagonal collapse to single-site collapse under total-density attraction ($t=1$).** (a) Shift of the pair-superfluid boundary $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ at $n=2$ ($L=12$) under attractive $U_2/U_1$. (b) Cut along $U_1 = 0.1$ at $n=2$ ($L=12$) tracking $\mathrm{IPR}$ and $C_{\mathrm{NN}}$ from hexagonal collapse ($1/6$) to single-site collapse ($\mathrm{IPR} \to 1$, $C_{\mathrm{NN}} \to 0$).

---

## V. Representative Frustrated Quantum Models Unlocked by BPQMC

Theorem 1 applies far beyond the onsite two-flavor Bose-Hubbard Hamiltonian of Eq. (4). Before turning to specific open problems, it is instructive to see why fixed-particle-number BPQMC simultaneously breaks through two distinct barriers that block conventional world-line/stochastic-series-expansion (SSE) QMC on one side and finite-temperature grand-canonical BAFQMC on the other:

1. *Overcoming local-loop phase frustration:* World-line and SSE algorithms decompose the partition function into classical space-time trajectories of individual bosons in the local site basis. Whenever a boson traverses a closed lattice loop carrying an odd number of positive hopping bonds ($t > 0$), a synthetic magnetic flux ($e^{\mathrm{i}\theta_{ij}}$), an antiferromagnetic exchange loop ($J_{\mathrm{ex}} > 0$), or a positive four-site ring-exchange amplitude ($J_{\mathrm{ring}} > 0$), individual trajectories pick up negative or complex phase factors and trigger an exponential sign problem. Auxiliary-field QMC integrates out all bosonic trajectories globally at fixed auxiliary field $\phi$, replacing local path weights with a single global overlap protected by antiunitary time-reversal symmetry $\Theta^2 = +I$.
2. *Overcoming grand-canonical Bose-pole divergences:* Finite-temperature grand-canonical BAFQMC sums over all particle numbers $0, 1, 2, \ldots, \infty$ to obtain the inverse determinant $[\det(I - \mathcal{B}(\beta,0))]^{-1}$, which converges only if every eigenvalue of $\mathcal{B}(\beta,0)$ stays strictly inside the unit circle ($\rho(\mathcal{B}) < 1$) for *every* auxiliary-field configuration $\phi \in (-\infty, +\infty)$ [95]. This bound forces the chemical potential below the noninteracting band bottom ($\mu < \varepsilon_{\min}$, excluding dense zero-temperature phases) and forbids any interaction channel decoupled by an unbounded real auxiliary field, because large field excursions push eigenvalues of $\mathcal{B}$ across unity and hit Bose-pole singularities $\det(I - \mathcal{B}) = 0$. Working directly at fixed particle number $N_{\mathrm{tot}}$ eliminates the infinite occupation sum altogether: configuration weights in BPQMC are finite-degree polynomials $[P^\dagger \mathcal{B}(2\theta,0)P]^{N_b}$ or $\operatorname{per}[P^\dagger \mathcal{B}(2\theta,0)P]$ free of denominator poles, so Gaussian auxiliary-field integrals converge unconditionally at any boson density.

This pole-free convergence gives BPQMC a transparent building-block recipe for sign-problem-free interactions. Let $\Theta$ ($\Theta^2 = +I$) be an antiunitary time-reversal symmetry of the one-body Hamiltonian $\hat H_0$. Any Hermitian one-body operator decomposes into $\Theta$-odd components ($\Theta \hat O_- \Theta^{-1} = -\hat O_-$) and $\Theta$-even components ($\Theta \hat O_+ \Theta^{-1} = +\hat O_+$). Consider any interaction built from repulsive squares of $\Theta$-odd operators and attractive squares of $\Theta$-even operators:

$$
\hat H_{\mathrm{int}} = \sum_{\gamma} \lambda_{-,\gamma} \hat O_{-,\gamma}^2 - \sum_{\eta} \lambda_{+,\eta} \hat O_{+,\eta}^2
    \qquad (\lambda_{-,\gamma} \ge 0,\; \lambda_{+,\eta} \ge 0). \tag{S26}
$$

Applying the Gaussian Hubbard-Stratonovich identity decouples the repulsive $\Theta$-odd squares into imaginary slice exponents $\mathrm{i}\sqrt{2\Delta\tau\lambda_{-,\gamma}}\,\phi_{-,\gamma}\hat O_{-,\gamma}$ and the attractive $\Theta$-even squares into real slice exponents $\sqrt{2\Delta\tau\lambda_{+,\eta}}\,\phi_{+,\eta}\hat O_{+,\eta}$, with real Gaussian fields $\phi_{\pm} \in (-\infty, +\infty)$. Because $\Theta$ is antiunitary, it conjugates $\mathrm{i} \mapsto -\mathrm{i}$ while flipping $\hat O_{-,\gamma} \mapsto -\hat O_{-,\gamma}$, so the two minus signs cancel:

$$
\Theta \left(\mathrm{i}\phi_{-,\gamma}\hat O_{-,\gamma}\right) \Theta^{-1} = (-\mathrm{i})\phi_{-,\gamma}(-\hat O_{-,\gamma}) = +\mathrm{i}\phi_{-,\gamma}\hat O_{-,\gamma}, \qquad
    \Theta \left(\phi_{+,\eta}\hat O_{+,\eta}\right) \Theta^{-1} = +\phi_{+,\eta}\hat O_{+,\eta}. \tag{S27}
$$

Every slice therefore commutes with $\Theta$ ($\Theta^2 = +I$) and satisfies Theorem 1 at arbitrary particle number.

An immediately useful identity follows for two-component (or two-layer) bosonic systems where $\Theta = \sigma_x \mathcal{K}$ exchanges sectors $a$ and $b$. Pairing any Hermitian one-body operator $\hat O_a$ on sector $a$ with its time-reversal image $\hat O_b = \Theta \hat O_a \Theta^{-1}$ on sector $b$ forms a $\Theta$-odd difference $\hat O_a - \hat O_b$ and a $\Theta$-even sum $\hat O_a + \hat O_b$. Subtracting the two squares cancels the intra-sector self-squares $\hat O_a^2$ and $\hat O_b^2$ line by line:

$$
\frac{g}{4}\left(\hat O_a - \hat O_b\right)^2 - \frac{g}{4}\left(\hat O_a + \hat O_b\right)^2
    = \frac{g}{4}\left(\hat O_a^2 - 2\hat O_a\hat O_b + \hat O_b^2\right) - \frac{g}{4}\left(\hat O_a^2 + 2\hat O_a\hat O_b + \hat O_b^2\right)
    = -\,g\,\hat O_a \hat O_b
    \qquad (g > 0). \tag{S28}
$$

Below we show how Eqs. (S26) and (S28) open first-principles zero-temperature access to five long-debated classes of frustrated quantum matter.

### V.A. Plaquette ring-exchange models and the two-dimensional Bose-metal controversy

One of the deepest unsettled questions in quantum many-body physics is whether strongly interacting bosons in two or higher dimensions can evade both Bose-Einstein condensation and crystalline Mott localization down to $T = 0$, forming a compressible, gapless “Bose metal” despite having no Pauli exclusion principle [141–144]. Inspired by anomalous metallic regimes in thin-film superconductors, Josephson-junction arrays, and frustrated quantum magnets [143, 144], Paramekanti, Balents, and Fisher [141] and Motrunich and Fisher [142] proposed the two-dimensional exciton Bose liquid (and $d$-wave Bose liquid), in which four-site plaquette ring exchange suppresses single-boson condensation while preserving gapless collective excitations along extended one-dimensional “Bose surfaces” in momentum space [Fig. S9(b)]. While unfrustrated negative-sign ring exchange is accessible to world-line and SSE QMC [177, 178] and quasi-one-dimensional ladders support spin-Bose-metal phases in DMRG [179], variational studies in two dimensions suggest competing instabilities toward pair condensation or crystalline valence-bond order [180], leaving the thermodynamic-limit fate of a two-dimensional Bose metal fiercely debated. Settling this controversy requires unbiased simulations on large isotropic $L \times L$ lattices, yet frustrated positive-sign plaquette ring exchange ($J_{\mathrm{ring}} > 0$) inflicts a severe sign problem on world-line and SSE QMC [53, 54], gapless Bose surfaces violate area-law entanglement ($S_{\mathrm{ent}} \propto L\ln L$) and overwhelm two-dimensional tensor networks [36, 39], and real-field bond decouplings diverge at Bose poles in grand-canonical BAFQMC [95].

> **FIG. S9. Plaquette ring exchange and two-dimensional Bose-metal Bose surfaces.** (a) Elementary square plaquette $\square = (1,2,3,4)$, where opposite-flavor bosons on corners $(2,3)$ hop concertedly around the plaquette onto $(1,4)$ with frustrated positive amplitude $+J_{\mathrm{ring}} > 0$, decoupled via partner bond operators on opposite edges $(12)$ and $(34)$ (shaded bars). (b) First Brillouin zone $(k_x a, k_y a)$ showing the gapless $d$-wave Bose-surface lines $k_x = 0$ and $k_y = 0$ (red) of an exciton Bose liquid.

BPQMC resolves this impasse cleanly. Consider the two-flavor square-lattice ring-exchange Hamiltonian [Fig. S9(a)],

$$
\hat H_{\mathrm{ring}}
    = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right)
    + J_{\mathrm{ring}} \sum_{\square} \left(\hat a_1^\dagger \hat b_4^\dagger \hat a_2 \hat b_3 + \hat a_3^\dagger \hat b_2^\dagger \hat a_4 \hat b_1 + \mathrm{h.c.}\right)
    - J_{\mathrm{ring}} \sum_{\square} \sum_{e \subset \square} \left(\hat a_{e_1}^\dagger \hat b_{e_1}^\dagger \hat a_{e_2} \hat b_{e_2} + \mathrm{h.c.}\right), \tag{S29}
$$

supplemented by any onsite density interaction from Eq. (4). On each bond $(ij)$, define the Hermitian bond-hopping and bond-current operators for flavor $\sigma \in \{a,b\}$,

$$
\hat K_{\sigma,ij} = \hat\psi_{\sigma,i}^\dagger \hat\psi_{\sigma,j} + \hat\psi_{\sigma,j}^\dagger \hat\psi_{\sigma,i}, \qquad
    \hat J_{\sigma,ij} = \mathrm{i}\left(\hat\psi_{\sigma,i}^\dagger \hat\psi_{\sigma,j} - \hat\psi_{\sigma,j}^\dagger \hat\psi_{\sigma,i}\right), \tag{S30}
$$

which transform under $\Theta = \sigma_x \mathcal{K}$ as $\Theta \hat K_{a,ij}\Theta^{-1} = +\hat K_{b,ij}$ and $\Theta \hat J_{a,ij}\Theta^{-1} = -\hat J_{b,ij}$. On opposite bonds $(12)$ and $(34)$ of a plaquette, pairing $\hat O_a^{(1)} = \hat J_{a,12} + \hat J_{a,34}$ with $\hat O_b^{(1)} = -\hat J_{b,12} - \hat J_{b,34}$ and $\hat O_a^{(2)} = \hat K_{a,12} - \hat K_{a,34}$ with $\hat O_b^{(2)} = \hat K_{b,12} - \hat K_{b,34}$ in Eq. (S28) ($g = J_{\mathrm{ring}}/2 > 0$) expresses each plaquette term as two $\Theta$-odd repulsive squares minus two $\Theta$-even attractive squares:

$$
\begin{aligned}
    \hat H_{\square}^{(12,34)} ={}& \frac{J_{\mathrm{ring}}}{8}\Bigl[\bigl(\hat J_{a,12}+\hat J_{a,34}+\hat J_{b,12}+\hat J_{b,34}\bigr)^2 + \bigl(\hat K_{a,12}-\hat K_{a,34}-\hat K_{b,12}+\hat K_{b,34}\bigr)^2\Bigr] \\
    &- \frac{J_{\mathrm{ring}}}{8}\Bigl[\bigl(\hat J_{a,12}+\hat J_{a,34}-\hat J_{b,12}-\hat J_{b,34}\bigr)^2 + \bigl(\hat K_{a,12}-\hat K_{a,34}+\hat K_{b,12}-\hat K_{b,34}\bigr)^2\Bigr] \\
    ={}& J_{\mathrm{ring}}\left(\hat a_1^\dagger \hat b_4^\dagger \hat a_2 \hat b_3 + \hat a_3^\dagger \hat b_2^\dagger \hat a_4 \hat b_1 + \mathrm{h.c.}\right)
    - J_{\mathrm{ring}} \sum_{e \in \{(12),(34)\}} \left(\hat a_{e_1}^\dagger \hat b_{e_1}^\dagger \hat a_{e_2} \hat b_{e_2} + \mathrm{h.c.}\right).
\end{aligned} \tag{S31}
$$

Adding the $90^\circ$-rotated partner $\hat H_{\square}^{(23,41)}$ restores full square-lattice symmetry while keeping every auxiliary-field slice strictly invariant under $\Theta = \sigma_x \mathcal{K}$ ($\Theta^2 = +I$), turning two-dimensional ring-exchange Bose-metal candidates into scalable, sign-problem-free ground-state simulations.

### V.B. Symmetry-protected bosonic integer quantum Hall matter and spin-orbit-coupled topological transitions

In electronic systems, band topology alone suffices to produce integer quantum Hall plateaus; for bosons, where noninteracting particles trivially condense at the bottom of the lowest band, stabilizing a bosonic integer quantum Hall phase—the archetype of an interacting symmetry-protected topological phase with quantized Hall conductance $\sigma_{xy} = 2$ and counter-propagating charged and neutral edge currents without intrinsic fractionalization [145–147, 181–184]—requires strong interactions intertwined with magnetic flux [Fig. S10(b)]. Closely related gauge-frustrated regimes are actively explored in optical flux lattices, laser-assisted Hofstadter/Haldane optical lattices, and two- or three-dimensional Raman spin-orbit-coupled quantum gases [22, 23, 25, 29, 149, 155, 156, 185–187], where the nature of bulk quantum phase transitions between superfluids, stripe supersolids, and topological Hall insulators remains intensely debated. Yet every standard large-scale method faces a severe bottleneck: complex Peierls phases $e^{\pm\mathrm{i}\theta_{ij}}$ assign oscillating Aharonov-Bohm phases to closed world-line loops and break local-basis QMC, narrow DMRG cylinders suffer strong aspect-ratio finite-size bias near two-dimensional bulk plateau transitions [183, 184], and grand-canonical BAFQMC is confined below the single-particle band bottom ($\mu < \varepsilon_{\min}$) [95], unable to reach the dense integer lattice filling ($\nu = 1$ per component) where incompressible topological plateaus form at $T = 0$.

> **FIG. S10. Time-reversal-symmetric opposite-flux lattices and bosonic integer quantum Hall edge structure.** (a) Two bosonic components experiencing opposite synthetic magnetic fluxes $+\Phi$ and $-\Phi$ ($t_{ij}e^{\pm\mathrm{i}\theta_{ij}}$) coupled by inter-component Raman spin-flip tunneling $w_{ij}$. (b) At dense integer lattice filling ($\nu = 1$ per component), strong interactions stabilize a bosonic integer quantum Hall bulk ($\sigma_{xy}=2$) hosting counter-propagating downstream charged edge modes ($\hat\rho_a + \hat\rho_b$, solid blue) and upstream neutral edge modes ($\hat\rho_a - \hat\rho_b$, dashed red).

In BPQMC, consider two bosonic components subject to opposite synthetic magnetic fluxes together with symmetric Raman spin-flip tunneling [Fig. S10(a)]:

$$
\hat H_{\mathrm{SOC}}
    = \sum_{i,j} t_{ij}\left(e^{+\mathrm{i}\theta_{ij}} \hat a_i^\dagger \hat a_j + e^{-\mathrm{i}\theta_{ij}} \hat b_i^\dagger \hat b_j\right)
    + \sum_{i,j} \left(w_{ij} \hat a_i^\dagger \hat b_j + w_{ij}^* \hat b_i^\dagger \hat a_j\right), \tag{S32}
$$

with real symmetric hopping $t_{ij} = t_{ji}$, arbitrary lattice gauge phases $\theta_{ij} = -\theta_{ji}$ (such as opposite Hofstadter fluxes or Haldane loop phases), and complex symmetric spin-flip amplitudes $w_{ij} = w_{ji} \in \mathbb{C}$. Under $\Theta = \sigma_x \mathcal{K}$, flavor exchange and complex conjugation swap $e^{+\mathrm{i}\theta_{ij}}\hat a_i^\dagger \hat a_j \leftrightarrow e^{-\mathrm{i}\theta_{ij}}\hat b_i^\dagger \hat b_j$ and map $w_{ij}\hat a_i^\dagger \hat b_j \mapsto w_{ij}^*\hat b_i^\dagger \hat a_j = w_{ji}^*\hat b_i^\dagger \hat a_j$, leaving $\hat H_{\mathrm{SOC}}$ strictly $\Theta$-invariant ($\Theta^2 = +I$). Coupled to any interaction of the form (S26), BPQMC projects directly at exact integer filling $\nu = 1$ per component on large two-dimensional tori at $O(N_\tau N^2)$ sweep cost, opening first-principles access to bulk bosonic quantum Hall transitions, counter-propagating edge correlations, and spin-orbit-coupled supersolid criticality [25, 146, 155, 156, 184, 186].

### V.C. Long-range dipolar atomic bilayers and moir\'e excitonic condensates

Two experimental revolutions—ultracold dipolar atomic and polar-molecule quantum simulators spanning sub-50-nm-separated dysprosium bilayers, erbium optical-lattice solids, and Bose-condensed dipolar molecules [26, 32, 128, 158, 159, 188, 189] alongside semiconductor and transition-metal-dichalcogenide moir\'e bilayers realizing strongly correlated interlayer excitonic condensates and dipolar excitonic insulators [154, 160, 190–196]—have brought long-range interacting bosonic bilayers to the forefront of condensed-matter and atomic physics. Across both communities, a central open controversy concerns how frustrated triangular, honeycomb, or moir\'e lattice geometry interplays with competing intralayer $1/r^3$ (or screened Coulomb) repulsion and strong interlayer attraction at $T = 0$, governing competing pathways among dipolar Wigner crystals, pair superfluids, paired supersolids combining crystalline order with interlayer coherence, and self-bound multilayer quantum droplets [158, 160, 189, 196, 197]. Mean-field Gross-Pitaevskii theory misses non-condensed pair order and strong lattice quantum fluctuations, frustrated moir\'e or triangular hopping ($t > 0$ or valley-flux hopping) blocks worm and world-line QMC [45, 49, 51], and long-range interactions generate dense long-distance entanglement that limits two-dimensional tensor networks.

> **FIG. S11. Long-range dipolar and moir\'e excitonic bilayer geometry.** Two parallel two-dimensional lattice layers separated by subwavelength distance $d$ with out-of-plane polarized dipole moments (or interlayer excitonic dipoles), combining side-by-side intralayer repulsion $+V_{\mathrm{intra}}(r) > 0$ within each layer with head-to-tail interlayer attraction $-V_{\mathrm{inter}}(r) < 0$ across layers.

Starting directly from the microscopic experimental bilayer Hamiltonian sketched in Fig. S11,

$$
\hat H_{\mathrm{bilayer}}
    = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right)
    + \frac{1}{2}\sum_{i,j} V_{\mathrm{intra},ij}\left(\hat n_{a,i}\hat n_{a,j} + \hat n_{b,i}\hat n_{b,j}\right)
    - \sum_{i,j} V_{\mathrm{inter},ij}\,\hat n_{a,i}\hat n_{b,j}, \tag{S33}
$$

rewriting the layer densities in terms of relative ($\hat n_{a,i} - \hat n_{b,i}$) and total ($\hat n_{a,i} + \hat n_{b,i}$) channels transforms the interaction identically into

$$
\hat H_{\mathrm{LR}}
    = \frac{1}{2}\sum_{i,j} V^{(-)}_{ij}\left(\hat n_{a,i} - \hat n_{b,i}\right)\left(\hat n_{a,j} - \hat n_{b,j}\right)
    - \frac{1}{2}\sum_{i,j} V^{(+)}_{ij}\left(\hat n_{a,i} + \hat n_{b,i}\right)\left(\hat n_{a,j} + \hat n_{b,j}\right), \tag{S34}
$$

with $V^{(-)}_{ij} = \frac{1}{2}(V_{\mathrm{inter},ij} + V_{\mathrm{intra},ij})$ and $V^{(+)}_{ij} = \frac{1}{2}(V_{\mathrm{inter},ij} - V_{\mathrm{intra},ij})$. Whenever the Fourier components satisfy $V^{(-)}(\boldsymbol{q}) \ge 0$ and $V^{(+)}(\boldsymbol{q}) \ge 0$ across the Brillouin zone—including subwavelength dipolar optical-lattice bilayers ($d \ll a_{\mathrm{lat}}$, where head-to-tail rung attraction $V_{\mathrm{inter},ii} \propto 2/d^3$ strongly dominates nearest-neighbor intralayer repulsion $V_{\mathrm{intra},\langle ij\rangle} \propto 1/a_{\mathrm{lat}}^3$ under Feshbach-tuned onsite contact interaction so that $V_{\mathrm{inter}}(\boldsymbol{q}) \ge V_{\mathrm{intra}}(\boldsymbol{q}) \ge 0$) [128, 158, 197]—diagonalizing the interaction kernels in momentum space places Eq. (S34) directly into the sign-problem-free cone (S26) on arbitrary frustrated lattices and at arbitrary layer filling.

### V.D. Correlated pair hopping and frustrated antiferromagnetic pseudospin XY magnets

Two-component ultracold bosons in optical lattices, polar-molecule arrays, and Rydberg dipolar simulators naturally realize tunable pseudospin superexchange alongside correlated pair tunneling [115, 116, 188, 198–203]. When such two-component bosons populate non-bipartite triangular or kagome lattices, off-diagonal antiferromagnetic pseudospin XY exchange $+J_{\mathrm{ex}}(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+)$ ($\hat S_i^+ \equiv \hat a_i^\dagger \hat b_i$, $J_{\mathrm{ex}} > 0$) competes directly with coherent pair co-hopping $-J_{\mathrm{pair}}(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.})$ [Fig. S12]. Whether geometric frustration in this coupled pseudospin-superfluid arena stabilizes $120^\circ$ vector-chiral order, vestigial chiral spin liquids, lattice supersolids, or unconventional continuous superfluid-to-pair-superfluid transitions has been intensely studied for decades [4–6, 9, 200, 203], yet antiferromagnetic XY exchange $J_{\mathrm{ex}} > 0$ violates the Marshall sign rule around every three-site triangular loop [$(-J_{\mathrm{ex}})^3 < 0$] [53, 54, 204] and causes an immediate sign problem in world-line and SSE QMC.

> **FIG. S12. Correlated off-diagonal bond interactions on non-bipartite triangular plaquettes.** (a) Coherent bond pair co-hopping $-J_{\mathrm{pair}}(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.})$ moving local $ab$ pairs across bonds. (b) Frustrated antiferromagnetic inter-flavor pseudospin XY exchange $+J_{\mathrm{ex}}(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+)$ ($J_{\mathrm{ex}} > 0$), which frustrates closed three-site loops.

Using the bond hopping $\hat K_{\sigma,ij}$ ($\Theta \hat K_{a,ij}\Theta^{-1} = +\hat K_{b,ij}$) and bond current $\hat J_{\sigma,ij}$ ($\Theta \hat J_{a,ij}\Theta^{-1} = -\hat J_{b,ij}$) of Eq. (S30), the partner identity (S28) makes both $+g\,\hat J_{a,ij}\hat J_{b,ij}$ ($g \ge 0$) and $-g'\,\hat K_{a,ij}\hat K_{b,ij}$ ($g' \ge 0$) independently sign-problem-free:

$$
\begin{aligned}
    \hat H_{\mathrm{bond},ij}
    ={}& \frac{g}{4}\Bigl[\bigl(\hat J_{a,ij}+\hat J_{b,ij}\bigr)^2 - \bigl(\hat J_{a,ij}-\hat J_{b,ij}\bigr)^2\Bigr]
       + \frac{g'}{4}\Bigl[\bigl(\hat K_{a,ij}-\hat K_{b,ij}\bigr)^2 - \bigl(\hat K_{a,ij}+\hat K_{b,ij}\bigr)^2\Bigr] \\
    ={}& (g - g')\left(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+\right)
       - (g + g')\left(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.}\right)
       \qquad (g \ge 0,\; g' \ge 0).
\end{aligned} \tag{S35}
$$

Setting $g = g' = J_{\mathrm{pair}}/2 > 0$ yields pure pair co-hopping $-J_{\mathrm{pair}}(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.})$, whereas choosing $g > g' \ge 0$ (for instance $g = J_{\mathrm{ex}} > 0, g' = 0$) realizes frustrated antiferromagnetic pseudospin XY exchange $+J_{\mathrm{ex}}(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+)$ accompanied by unfrustrated pair hopping on arbitrary triangular, kagome, or three-dimensional non-bipartite lattices, combinable with antiferromagnetic Ising relative-density repulsion $+J_z (\hat n_{a,i}-\hat n_{b,i})(\hat n_{a,j}-\hat n_{b,j})$ ($J_z \ge 0$) from Eq. (S34).

### V.E. Three-dimensional frustrated pyrochlore and hyperkagome flat-band matter

Extending geometric flat-band frustration from two dimensions into three spatial dimensions—onto the corner-sharing tetrahedra of the pyrochlore lattice ($N = 4L^3$) and corner-sharing triangles of the hyperkagome lattice ($N = 12L^3$)—exposes one of the starkest computational blind spots in modern many-body physics [113, 153, 205–211]. While unfrustrated bosonic hopping or unfrustrated quantum spin-ice regimes on the pyrochlore lattice permit world-line and SSE simulations [212, 213], frustrated positive hopping $t > 0$—recently brought into sharp experimental focus by angle-resolved photoemission discoveries of three-dimensional pyrochlore flat bands in $\mathrm{CaNi_2}$ and $\mathrm{CuV_2S_4}$ [157, 173, 214, 215]—defeats all traditional unbiased methods. Under $t > 0$, destructive interference across three-dimensional tetrahedral networks flattens the lowest single-boson band across the entire three-dimensional Brillouin zone, supporting six-site compact localized eigenstates around puckered or planar hexagonal loops where outward hopping cancels onto both in-plane vertices and out-of-plane three-dimensional tetrahedral apices [Fig. S13]. Whether quantum fluctuations and virtual pair co-hopping in three dimensions stabilize a three-dimensional flat-band pair superfluid, trigger kinetically arrested six-site tetrahedral-ring collapse, or produce unconventional three-dimensional flat-band quantum criticality remains virtually unexplored by unbiased numerics: area-law entanglement in three dimensions grows as $S_{\mathrm{ent}} \propto L^2$ (forcing tensor-network bond dimensions to scale exponentially as $e^{c L^2}$), exact diagonalization barely reaches a single $2\times 2\times 2$ pyrochlore supercell ($32$ sites), and world-line/SSE QMC fails on every triangular face of every tetrahedron.

> **FIG. S13. Three-dimensional pyrochlore flat-band frustration and compact localized hexagonal ring.** Six alternating upward- and downward-pointing corner-sharing regular tetrahedra of the three-dimensional pyrochlore lattice ($t > 0$) surround an alternating $(+,-,+,-,+,-)$ six-site flat-band state ($\varepsilon_{\mathrm{flat}} = -2t$), whose outward hopping amplitudes cancel $(+1)+(-1)=0$ onto every shared in-plane and out-of-plane tetrahedral vertex (open circles).

Because Theorem 1 holds in any spatial dimension and condensate closure carries zero entanglement-cut bottleneck, BPQMC simulates three-dimensional pyrochlore and hyperkagome lattices on an equal footing with two dimensions: propagating single-particle orbital vectors across $N = 4L^3$ sites with sparse nearest-neighbor hopping requires only $O(N_\tau N)$ operations per sweep. Systems of $L = 10$ to $16$ ($N = 4000$ to $16\,384$ frustrated pyrochlore sites) are therefore directly accessible to sign-problem-free ground-state projection, opening an unexplored three-dimensional frontier of frustrated bosonic matter.
