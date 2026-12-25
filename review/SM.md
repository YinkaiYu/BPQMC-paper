# Supplemental Material: Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`SM.tex`](../SM.tex). Canonical edits are applied to `SM.tex` and refreshed via `scripts/sync-review.py`.*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Baseline:** `review-r2` (`1db4a8a`) — Clean baseline — zero diff highlights.

---

## Review Map

- I. Hubbard-Stratonovich Decoupling and Symmetric Trotter Structure
  - I.A. Symmetric second-order Trotter-Suzuki factorization
  - I.B. Gaussian Hubbard-Stratonovich identities
- II. Fixed-Number Product Trial States and Vector Algorithm
  - II.A. Normalization and two-state overlap
  - II.B. Closure under one-body Gaussian propagators
  - II.C. Equal-time Green's function, $n$-body correlations, and shot-noise estimators
  - II.D. Fast local updates and vector stabilization
  - II.E. Two-flavor trial states
- III. Time-Reversal Symmetry Proofs and Bosonic Permanents
  - III.A. Single-orbital states under $\Theta^2 = +I$
  - III.B. Two-orbital bosonic permanents under $\Theta^2 = +I$
  - III.C. Why $\Theta^2 = -I$ fails in bosonic projector QMC
- IV. Exact-Diagonalization Benchmarks and Simulation Observables
- V. Droplet Bogoliubov Theory, Kagome Collapse, and Extended Diagnostics
  - V.A. Bogoliubov derivation of compressible triangular-lattice droplets
  - V.B. Kagome flat-band collapse and extended finite-size diagnostics

---

## I. Hubbard-Stratonovich Decoupling and Symmetric Trotter Structure

This Supplemental Material presents step-by-step derivations, benchmark validations, and extended finite-size diagnostics in the exact notation of the main text. We begin by setting up the canonical two-flavor Hamiltonian, verifying the second-order imaginary-time discretization, and completing the Gaussian Hubbard-Stratonovich (HS) identities that decouple both interaction channels into one-body operators.

Consider two bosonic flavors $\hat a_i$ and $\hat b_i$ residing on a lattice of $N$ sites ($N = L^2$ on the triangular lattice and $N = 3L^2$ on the kagome lattice), with local number operators $\hat n_{a,i} = \hat a_i^\dagger \hat a_i$ and $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$ obeying $[\hat a_i, \hat a_j^\dagger] = [\hat b_i, \hat b_j^\dagger] = \delta_{ij}$ and $[\hat a_i, \hat b_j^\dagger] = 0$. Working in a fixed particle-number sector with $N_a = N_b$ bosons per flavor ($N_{\mathrm{tot}} = 2N_b$ bosons total, total filling $n = N_{\mathrm{tot}}/N$), the Hamiltonian of Eq. (4) separates into a quadratic hopping part and an onsite interaction part,

$$
\hat H = \hat H_0 + \hat H_{\mathrm{int}}, \qquad
    \hat H_0 = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right), \qquad
    \hat H_{\mathrm{int}} = U_1 \sum_{i=1}^{N} \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_{i=1}^{N} \left(\hat n_{a,i} + \hat n_{b,i}\right)^2, \tag{S1}
$$

where $t > 0$ denotes frustrated nearest-neighbor hopping, $U_1 \ge 0$ is the repulsive relative-density coupling, and $U_2 \le 0$ is the attractive total-density coupling.

### I.A. Symmetric second-order Trotter-Suzuki factorization

To evolve a trial state by total imaginary time $2\theta = N_\tau \Delta\tau$, we divide the projection interval into $N_\tau$ equal slices of width $\Delta\tau$. Expanding the symmetric product $e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0}$ via the Baker-Campbell-Hausdorff series confirms cancellation of all terms at order $\Delta\tau^2$:

$$
\begin{aligned}
    e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0}
    &= \left(1 - \frac{\Delta\tau}{2}\hat H_0 + \frac{\Delta\tau^2}{8}\hat H_0^2\right)
       \left(1 - \Delta\tau \hat H_{\mathrm{int}} + \frac{\Delta\tau^2}{2}\hat H_{\mathrm{int}}^2\right)
       \left(1 - \frac{\Delta\tau}{2}\hat H_0 + \frac{\Delta\tau^2}{8}\hat H_0^2\right) + O(\Delta\tau^3) \\
    &= 1 - \Delta\tau(\hat H_0 + \hat H_{\mathrm{int}}) + \frac{\Delta\tau^2}{2}(\hat H_0 + \hat H_{\mathrm{int}})^2 + O(\Delta\tau^3)
    = e^{-\Delta\tau \hat H} + O(\Delta\tau^3).
\end{aligned} \tag{S2}
$$

Multiplying $N_\tau = 2\theta/\Delta\tau$ slices accumulates a global discretization error of order $N_\tau \Delta\tau^3 = O(\Delta\tau^2)$ [72, 105]:

$$
e^{-2\theta \hat H}
    = \prod_{\ell=1}^{N_\tau} \left( e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0} \right) + O(\Delta\tau^2). \tag{S3}
$$

Because all onsite operators $\hat n_{a,i}$ and $\hat n_{b,i}$ commute mutually across sites and flavors, the interaction slice factorizes exactly into local site factors,

$$
e^{-\Delta\tau \hat H_{\mathrm{int}}}
    = \prod_{i=1}^{N} e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2}. \tag{S4}
$$

### I.B. Gaussian Hubbard-Stratonovich identities

To decouple each quartic interaction channel into a one-body potential, we introduce an auxiliary real Gaussian field [66, 67]. A key feature of working at fixed particle number is that every configuration weight is a finite-degree polynomial of single-particle matrix elements, so both repulsive ($U_1 \ge 0$) and attractive ($U_2 \le 0$) Gaussian channels remain completely finite across arbitrary auxiliary-field values without grand-canonical trace-convergence restrictions. Because $\hat O_\gamma = \hat n_{a,i} \mp \hat n_{b,i}$ has integer eigenvalues and commutes with scalars, completing the square in the exponent evaluates the Gaussian integral directly:

$$
\int_{-\infty}^{\infty} \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\, e^{-\frac{1}{2}\phi^2 + \alpha_\gamma \phi \hat O_\gamma}
    = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2} \int_{-\infty}^{\infty} \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\, e^{-\frac{1}{2}(\phi - \alpha_\gamma \hat O_\gamma)^2}
    = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2}, \tag{S5}
$$

where the Gaussian contour shift $\phi \to \phi + \alpha_\gamma \hat O_\gamma$ is valid for any complex coefficient $\alpha_\gamma \in \mathbb{C}$ by analyticity of $e^{-z^2/2}$. Matching $\frac{1}{2}\alpha_\gamma^2 = -\Delta\tau g_\gamma$ selects the two distinct real-field branches for the two physical channels of Eq. (S1):

$$
e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2}
    = \int \frac{\mathrm{d}\phi_{1,i\ell}}{\sqrt{2\pi}}\,
       e^{-\frac{1}{2}\phi_{1,i\ell}^2 + \mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}(\hat n_{a,i} - \hat n_{b,i})}
       \qquad (U_1 \ge 0,\; \alpha_1 = \mathrm{i}\sqrt{2\Delta\tau U_1}), \tag{S6}
$$

$$
e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2}
    = \int \frac{\mathrm{d}\phi_{2,i\ell}}{\sqrt{2\pi}}\,
       e^{-\frac{1}{2}\phi_{2,i\ell}^2 + \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}(\hat n_{a,i} + \hat n_{b,i})}
       \qquad (U_2 \le 0,\; \alpha_2 = \sqrt{-2\Delta\tau U_2}). \tag{S7}
$$

In Eq. (S6), the repulsive coupling $U_1 \ge 0$ produces an imaginary coupling $+\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}$ on flavor $a$ and its exact complex conjugate $-\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}$ on flavor $b$. In Eq. (S7), the attractive coupling $U_2 \le 0$ produces a shared real coupling $+\sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}$ on both flavors.

Collecting the nearest-neighbor hopping matrix $T_{ij} = \Delta\tau t$ ($T = T^{\mathsf{T}} \in \mathbb{R}^{N\times N}$) and the diagonal auxiliary-field potential matrix $V(\phi_\ell)$ with entries

$$
V_{ii}(\phi_\ell) = -\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell} - \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}, \tag{S8}
$$

each symmetric time slice acts on flavor $a$ via $e^{-\frac{1}{2}\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} e^{-\hat{\boldsymbol{a}}^\dagger V(\phi_\ell) \hat{\boldsymbol{a}}} e^{-\frac{1}{2}\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ and on flavor $b$ via the complex-conjugate potential $V^*(\phi_\ell)$. Consequently, the full $N_\tau$-slice single-particle propagators satisfy $\mathcal{B}_b(\tau_2,\tau_1) = \mathcal{B}_a(\tau_2,\tau_1)^*$.

---

## II. Fixed-Number Product Trial States and Vector Algorithm

In general many-boson systems, evaluating overlaps between arbitrary Fock states requires computing matrix permanents whose exact cost scales exponentially with particle number [107]. This section shows step by step how choosing product trial condensates eliminates that bottleneck, collapsing every configuration overlap, equal-time observable, and local Metropolis update onto $N$-component vector arithmetic.

### II.A. Normalization and two-state overlap

Let $P = (P_1, \ldots, P_N)^{\mathsf{T}} \in \mathbb{C}^N$ be a single-particle orbital vector, and define the $N_b$-boson trial condensate

$$
|\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle,
    \qquad \hat{\boldsymbol{a}}^\dagger P \equiv \sum_{i=1}^N \hat a_i^\dagger P_i. \tag{S9}
$$

To compute the overlap between two unnormalized condensates $|\Phi_T^{(1)}(P_L)\rangle$ and $|\Phi_T^{(1)}(P_R)\rangle$, expand both $N_b$-fold products in the site basis:

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \frac{1}{N_b!} \sum_{i_1,\ldots,i_{N_b}=1}^N \sum_{j_1,\ldots,j_{N_b}=1}^N (P_L^*)_{i_1}\cdots (P_L^*)_{i_{N_b}} (P_R)_{j_1}\cdots (P_R)_{j_{N_b}}
      \langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle. \tag{S10}
$$

Contracting all $N_b$ annihilation operators rightward against the creation operators via $[\hat a_i, \hat a_j^\dagger] = \delta_{ij}$ sums over the symmetric group $S_{N_b}$ of all $N_b!$ permutations, giving $\langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle = \sum_{\pi \in S_{N_b}} \prod_{m=1}^{N_b} \delta_{i_m, j_{\pi(m)}}$. Because every permutation yields the identical product $\prod_{m=1}^{N_b} \sum_{i=1}^N (P_L^*)_i (P_R)_i = (P_L^\dagger P_R)^{N_b}$, summing over all $N_b!$ terms cancels the $1/N_b!$ normalization factor exactly:

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \left(P_L^\dagger P_R\right)^{N_b}. \tag{S11}
$$

In particular, setting $P_L = P_R = P$ shows that $|\Phi_T^{(1)}(P)\rangle$ has unit norm whenever $P^\dagger P = 1$.

### II.B. Closure under one-body Gaussian propagators

The central algebraic simplification of our projector algorithm is that one-body Gaussian evolution maps any single-orbital condensate directly onto another single-orbital condensate, replacing $N_b$-particle Fock-space propagation with $N$-component vector multiplication. To prove this closure explicitly, let $\hat H_{\mathrm{1b}} = \hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}} = \sum_{jk} \hat a_j^\dagger T_{jk} \hat a_k$ for an arbitrary $N\times N$ complex matrix $T$, and define the similarity-transformed row vector of creation operators $\hat{\boldsymbol{A}}(\lambda) \equiv e^{-\lambda \hat H_{\mathrm{1b}}} \hat{\boldsymbol{a}}^\dagger e^{\lambda \hat H_{\mathrm{1b}}}$. Differentiating with respect to $\lambda$ yields

$$
\frac{\mathrm{d}}{\mathrm{d}\lambda} \hat A_i(\lambda)
    = - e^{-\lambda \hat H_{\mathrm{1b}}} [\hat H_{\mathrm{1b}}, \hat a_i^\dagger] e^{\lambda \hat H_{\mathrm{1b}}}. \tag{S12}
$$

Using $[\hat a_j^\dagger \hat a_k, \hat a_i^\dagger] = \hat a_j^\dagger \delta_{ki}$ gives the explicit commutator

$$
[\hat H_{\mathrm{1b}}, \hat a_i^\dagger]
    = \sum_{j,k=1}^N T_{jk} \hat a_j^\dagger \delta_{ki}
    = \sum_{j=1}^N \hat a_j^\dagger T_{ji}
    = \left(\hat{\boldsymbol{a}}^\dagger T\right)_i. \tag{S13}
$$

Thus $\hat{\boldsymbol{A}}(\lambda)$ obeys the linear differential equation $\frac{\mathrm{d}}{\mathrm{d}\lambda} \hat{\boldsymbol{A}}(\lambda) = - \hat{\boldsymbol{A}}(\lambda) T$ with initial condition $\hat{\boldsymbol{A}}(0) = \hat{\boldsymbol{a}}^\dagger$. Integrating to $\lambda = 1$ gives $\hat{\boldsymbol{A}}(1) = \hat{\boldsymbol{a}}^\dagger e^{-T}$, which rearranges into the operator pulling identity

$$
e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger
    = \hat{\boldsymbol{a}}^\dagger e^{-T} e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}. \tag{S14}
$$

Commuting $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ past all $N_b$ factors of $(\hat{\boldsymbol{a}}^\dagger P)$ and using invariance of the Fock vacuum, $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}|0\rangle = |0\rangle$, proves algebraic closure:

$$
e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
    = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger e^{-T} P\right)^{N_b} |0\rangle
    = |\Phi_T^{(1)}(e^{-T} P)\rangle. \tag{S15}
$$

Iterating Eq. (S15) slice by slice through the imaginary-time propagator $\hat U(\tau_2, \tau_1) = \prod_\ell e^{-\hat{\boldsymbol{a}}^\dagger h_\ell(\phi_\ell) \hat{\boldsymbol{a}}}$ maps the ket and bra states onto $|\Phi_T^{(1)}(P_R(\tau))\rangle$ and $\langle \Phi_T^{(1)}(P_L(\tau))|$, where

$$
P_R(\tau) = \mathcal{B}(\tau,0)P, \qquad
    P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau), \qquad
    \mathcal{B}(\tau_2,\tau_1) = \prod_\ell e^{-h_\ell(\phi_\ell)}. \tag{S16}
$$

Inserting this propagated decomposition into Eq. (S11) yields Eq. (1) of the main text:

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \langle \Phi_T^{(1)}(P_L(\tau)) | \Phi_T^{(1)}(P_R(\tau)) \rangle
    = \left[P_L^\dagger(\tau) P_R(\tau)\right]^{N_b}
    = \left[P^\dagger \mathcal{B}(2\theta,0) P\right]^{N_b}. \tag{S17}
$$

### II.C. Equal-time Green's function, $n$-body correlations, and shot-noise estimators

For a fixed auxiliary-field configuration $\phi$ at imaginary time $\tau$, the equal-time normal-ordered Green's function is $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi = G_{ij}(\tau) - \delta_{ij}$, where $G_{ij}(\tau) = \langle \hat a_i \hat a_j^\dagger \rangle_\phi$. Introducing the $N\times N$ source matrix $E^{(ji)}$ with single nonzero entry $E^{(ji)}_{ji} = 1$ (so $\hat{\boldsymbol{a}}^\dagger E^{(ji)} \hat{\boldsymbol{a}} = \hat a_j^\dagger \hat a_i$), we evaluate $\overline{G}_{ij}(\tau)$ by logarithmic differentiation with respect to a source parameter $\lambda$:

$$
\begin{aligned}
\overline{G}_{ij}(\tau)
    &= \left.\frac{\partial}{\partial \lambda} \ln \langle \Phi_T^{(1)} | \hat U(2\theta,\tau) e^{\lambda \hat a_j^\dagger \hat a_i} \hat U(\tau,0) | \Phi_T^{(1)} \rangle \right|_{\lambda=0} \\
&= \left.\frac{\partial}{\partial \lambda} \ln \left( \left[ P^\dagger \mathcal{B}(2\theta,\tau) e^{\lambda E^{(ji)}} \mathcal{B}(\tau,0) P \right]^{N_b} \right) \right|_{\lambda=0} \\
&= N_b \frac{P_L^\dagger(\tau) E^{(ji)} P_R(\tau)}{P_L^\dagger(\tau) P_R(\tau)}
    = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)},
\end{aligned} \tag{S18}
$$

demonstrating explicitly that the equal-time Green's function collapses to a pure rank-1 outer product of the forward- and backward-propagated single-particle vectors.

General normal-ordered $n$-body expectation values follow directly from the bosonic ladder action on $|\Phi_T^{(1)}(P, N_b)\rangle$ (writing particle number explicitly). Because $[\hat a_j, (\hat{\boldsymbol{a}}^\dagger P)^{N_b}] = N_b P_j (\hat{\boldsymbol{a}}^\dagger P)^{N_b-1}$ and $\hat a_j |0\rangle = 0$,

$$
\hat a_j |\Phi_T^{(1)}(P, N_b)\rangle = \sqrt{N_b}\, P_j |\Phi_T^{(1)}(P, N_b-1)\rangle,
    \qquad
    \langle \Phi_T^{(1)}(P, N_b)| \hat a_i^\dagger = \langle \Phi_T^{(1)}(P, N_b-1)| P_i^* \sqrt{N_b}. \tag{S19}
$$

Applying these relations $n$ times on both sides ($n \le N_b$) yields

$$
\begin{aligned}
\langle \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} \rangle_\phi
    &= \frac{\langle \Phi_T^{(1)}(P_L, N_b) | \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} | \Phi_T^{(1)}(P_R, N_b) \rangle}{\langle \Phi_T^{(1)}(P_L, N_b) | \Phi_T^{(1)}(P_R, N_b) \rangle} \\
&= N_b(N_b-1)\cdots(N_b-n+1)\, (P_L^\dagger)_{i_1}\cdots (P_L^\dagger)_{i_n} (P_R)_{j_n}\cdots (P_R)_{j_1} \frac{(P_L^\dagger P_R)^{N_b - n}}{(P_L^\dagger P_R)^{N_b}} \\
&= \frac{N_b(N_b-1)\cdots(N_b-n+1)}{N_b^n}\, \overline{G}_{j_1 i_1} \cdots \overline{G}_{j_n i_n}.
\end{aligned} \tag{S20}
$$

For $n = 2$ intra-flavor density correlations, reordering $\hat n_{a,i} \hat n_{a,j} = \hat a_i^\dagger \hat a_j^\dagger \hat a_j \hat a_i + \delta_{ij} \hat a_i^\dagger \hat a_i$ gives

$$
\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi
    = \frac{N_b - 1}{N_b} \overline{G}_{ii} \overline{G}_{jj} + \delta_{ij} \overline{G}_{ii}, \tag{S21}
$$

while for two conjugate flavors $\langle \hat n_{a,i} \hat n_{b,j} \rangle_\phi = \langle \hat n_{a,i} \rangle_\phi \langle \hat n_{b,j} \rangle_\phi = \overline{G}_{ii} \overline{G}_{jj}^*$ and pair superfluid correlations evaluate to $\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle_\phi = \overline{G}_{ji} \overline{G}_{ji}^* = |\overline{G}_{ji}|^2$.

Equation (S21) also reveals an important distinction between the two localization estimators discussed in the main text. Summing $\langle \hat n_{a,i}^2 \rangle_\phi$ over all sites defines the standard inverse participation ratio $\mathrm{IPR} \equiv N_b^{-2} \sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}$, which carries the linear shot-noise contribution $N_b^{-2}\sum_i \overline{\langle \hat n_{a,i} \rangle_\phi} = 1/N_b$. In a uniform superfluid where $\langle \hat n_{a,i} \rangle \approx N_b/N$, $\mathrm{IPR} \approx 1/N_b + (N_b-1)/(N_b N) \approx 1/N_b + 1/N$, so the shot-noise term dominates whenever $n \ll 1$. Subtracting the onsite bosonic commutator isolates the configuration-mean-field estimator

$$
\overline{\mathrm{IPR}} \equiv \frac{1}{N_b^2} \sum_{i=1}^{N} \operatorname{Re}\overline{\langle \hat n_{a,i} \rangle_\phi^2},
    \qquad
    \overline{\xi} = \overline{\mathrm{IPR}}^{-1/2}, \tag{S22}
$$

which yields $\overline{\xi} \approx \sqrt{N} = L$ cleanly across the uniform phase even at dilute filling $n = 1/18$, whereas in dense droplets ($N_b \gg 10^2$) $\mathrm{IPR}$ and $\overline{\mathrm{IPR}}$ agree to better than one percent.

### II.D. Fast local updates and vector stabilization

Because the configuration overlap depends only on the inner product $P_L^\dagger(\tau) P_R(\tau)$, proposing a local onsite field update avoids matrix inversions altogether. When a Metropolis proposal alters a single onsite field at site $i$ and slice $\tau$, the diagonal slice exponential changes by $e^{-h_i'} = (1 + \Delta_i)e^{-h_i}$ with $\Delta_i = e^{-(h_i'-h_i)}-1$. Introducing $\Delta = \operatorname{diag}(0,\ldots,\Delta_i,\ldots,0)$, the single-particle overlap ratio updates directly via the diagonal entry of Eq. (S18):

$$
r_b \equiv \frac{P_L^\dagger(\tau) (I_N + \Delta) P_R(\tau)}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau). \tag{S23}
$$

Evaluating $r_b$ requires only $O(1)$ scalar arithmetic, and the single-flavor (or conjugate two-flavor) weight ratio is $r_b^{N_b}$ (or $|r_b|^{2N_b}$). On acceptance, only one entry $[P_R'(\tau)]_i = (1+\Delta_i)[P_R(\tau)]_i$ and the scalar overlap $(P_L^\dagger P_R)' = P_L^\dagger P_R + \Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i$ change. Propagating $P_R$ or $P_L^\dagger$ through each slice requires $O(N^2)$ operations in general (or $O(N)$ for nearest-neighbor sparse hopping), yielding $O(N_\tau N^2)$ total sweep complexity without matrix inversions.

During imaginary-time propagation, vector norms $\|P_R(\tau)\|_2$ and $\|P_L^\dagger(\tau)\|_2$ grow or decay exponentially with $\tau$. Replacing $P_R(\tau)$ and $P_L^\dagger(\tau)$ every $N_{\mathrm{wrap}}$ slices ($N_{\mathrm{wrap}} = 5$–$10$) by unit vectors $\tilde P_R(\tau) = P_R(\tau)/\|P_R(\tau)\|_2$ and $\tilde P_L^\dagger(\tau) = P_L^\dagger(\tau)/\|P_L^\dagger(\tau)\|_2$ keeps all numbers bounded without altering Eq. (S18) or Eq. (S23), because the norm factors cancel identically between numerator and denominator. Furthermore, evaluating $|r_b|^{2N_b} = \exp[2N_b \operatorname{Re}\ln(1 + \Delta_i \overline{G}_{ii}/N_b)]$ using a Taylor series for $\ln(1+z)$ at $|z| < 10^{-6}$ prevents floating-point overflow and cancellation even for $N_b > 10^6$.

### II.E. Two-flavor trial states

For two bosonic flavors $\hat{\boldsymbol{a}}$ and $\hat{\boldsymbol{b}}$ with $N_a = N_b$ and $\mathcal{B}_b = \mathcal{B}_a^*$, the conjugate product state Eq. (2),

$$
|\Phi_T^{(2)}(P)\rangle = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle, \tag{S24}
$$

has overlap $|P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \ge 0$, satisfies $\langle \hat a_i^\dagger \hat b_j \rangle_\phi = 0$ identically per configuration, and enforces $\langle \hat b_i^\dagger \hat b_j \rangle_\phi = \overline{G}_{ji}^*$. When cross-flavor hopping is present in the Hamiltonian, a symmetrized total-number condensate $|\tilde\Phi_T(P)\rangle = [(2N_b)!]^{-1/2} (\hat{\boldsymbol{a}}^\dagger P + \hat{\boldsymbol{b}}^\dagger P^*)^{2N_b} |0\rangle$ remains closed under one-body propagation and admits nonzero single-configuration cross-flavor Green's functions while recovering $[2\operatorname{Re}(P^\dagger \mathcal{B}_a P)]^{2N_b} \ge 0$ when cross-flavor terms vanish.

---

## III. Time-Reversal Symmetry Proofs and Bosonic Permanents

This section supplies the complete proofs of Theorem 1 for both single-orbital condensates and general two-orbital bosonic permanents under an antiunitary time-reversal operator $\Theta = U \mathcal{K}$ ($U^\dagger U = I$, $\mathcal{K}$ complex conjugation), and proves why antiunitary symmetry with $\Theta^2 = -I$ fails to protect bosonic weight positivity. Because $\Theta^2 = U U^* = \pm I$ and $U^\dagger = U^{-1}$, multiplying by $U^{\mathsf{T}}$ shows that $U^{\mathsf{T}} = U$ when $\Theta^2 = +I$ and $U^{\mathsf{T}} = -U$ when $\Theta^2 = -I$.

### III.A. Single-orbital states under $\Theta^2 = +I$

Suppose every HS-decoupled slice matrix $h_\ell(\phi_\ell)$ commutes with $\Theta = U\mathcal{K}$, so $U h_\ell(\phi_\ell)^* U^\dagger = h_\ell(\phi_\ell)$ and hence $U \mathcal{B}(2\theta,0)^* U^\dagger = \mathcal{B}(2\theta,0)$. For a single-orbital trial state $|\Phi_T^{(1)}(P)\rangle$ satisfying $P = \Theta P = U P^*$ under $\Theta^2 = +I$ ($U^{\mathsf{T}} = U$), we have $P^* = U^\dagger P$ and $P^{\mathsf{T}} = (U P^*)^{\mathsf{T}} = P^\dagger U^{\mathsf{T}} = P^\dagger U$. Conjugating the single-particle overlap gives

$$
\left(P^\dagger \mathcal{B} P\right)^*
    = P^{\mathsf{T}} \mathcal{B}^* P^*
    = \left(P^\dagger U\right) \left(U^\dagger \mathcal{B} U\right) \left(U^\dagger P\right)
    = P^\dagger \mathcal{B} P \in \mathbb{R}. \tag{S25}
$$

Raising this strictly real scalar to any even boson number $N_b = 2m$ ($m \in \mathbb{Z}_{\ge 1}$) guarantees $[P^\dagger \mathcal{B}(2\theta,0) P]^{2m} \ge 0$, proving the single-orbital part of Theorem 1. Physically, this applies to single-flavor attractive Bose-Hubbard models ($U_1 = 0$, $U_2 \le 0$) at even particle number.

### III.B. Two-orbital bosonic permanents under $\Theta^2 = +I$

Now consider a general $N_{\mathrm{m}}$-mode bosonic system with creation operators $\hat{\boldsymbol{\psi}}^\dagger$ and a one-body propagator $\hat U(2\theta,0)$ whose $N_{\mathrm{m}} \times N_{\mathrm{m}}$ matrix $\mathcal{B} \equiv \mathcal{B}(2\theta,0)$ commutes with $\Theta = U\mathcal{K}$ ($U \mathcal{B}^* U^\dagger = \mathcal{B}$), allowing arbitrary $\Theta$-invariant cross-flavor or spin-orbit couplings. Take a normalized two-orbital trial state pairing any single-particle vector $P_1 \equiv P$ ($P_1^\dagger P_1 = 1$) with its time-reversal partner $P_2 \equiv \Theta P = U P_1^*$,

$$
|\Phi_T^{(2)}(P_1, P_2)\rangle = \mathcal{N} \left(\hat{\boldsymbol{\psi}}^\dagger P_1\right)^{N_b} \left(\hat{\boldsymbol{\psi}}^\dagger P_2\right)^{N_b} |0\rangle, \tag{S26}
$$

with real normalization $\mathcal{N} > 0$ (reducing to $\mathcal{N} = 1/N_b!$ when $P_1^\dagger P_2 = 0$). Define the four single-particle overlap scalars

$$
\alpha \equiv P_1^\dagger \mathcal{B} P_1, \qquad
    \tilde\alpha \equiv P_2^\dagger \mathcal{B} P_2, \qquad
    \beta \equiv P_1^\dagger \mathcal{B} P_2, \qquad
    \tilde\beta \equiv P_2^\dagger \mathcal{B} P_1. \tag{S27}
$$

Substituting $P_2 = U P_1^*$ and $\mathcal{B}^* = U^\dagger \mathcal{B} U$ evaluates $\tilde\alpha$ directly:

$$
\tilde\alpha = (P_1^{\mathsf{T}} U^\dagger) \mathcal{B} (U P_1^*) = P_1^{\mathsf{T}} \mathcal{B}^* P_1^* = \left(P_1^\dagger \mathcal{B} P_1\right)^* = \alpha^*. \tag{S28}
$$

Similarly, conjugating $\beta$ and applying $U U^* = \pm I$ for $\Theta^2 = \pm I$ relates $\tilde\beta$ to $\beta^*$:

$$
\beta^* = \left(P_1^\dagger \mathcal{B} U P_1^*\right)^*
    = P_1^{\mathsf{T}} \mathcal{B}^* U^* P_1
    = P_1^{\mathsf{T}} \left(U^\dagger \mathcal{B} U\right) U^* P_1
    = \pm P_1^{\mathsf{T}} U^\dagger \mathcal{B} P_1
    = \pm P_2^\dagger \mathcal{B} P_1
    = \pm \tilde\beta \qquad (\Theta^2 = \pm I). \tag{S29}
$$

To evaluate the $2N_b$-boson overlap $\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle$, introduce propagated creation operators $\hat c_1^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_1)$ and $\hat c_2^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_2)$ alongside annihilation operators $\hat d_1 = P_1^\dagger \hat{\boldsymbol{\psi}}$ and $\hat d_2 = P_2^\dagger \hat{\boldsymbol{\psi}}$. Their canonical commutators are $[\hat d_1, \hat c_1^\dagger] = \alpha$, $[\hat d_1, \hat c_2^\dagger] = \beta$, $[\hat d_2, \hat c_1^\dagger] = \tilde\beta$, and $[\hat d_2, \hat c_2^\dagger] = \alpha^*$. Expanding $\langle 0 | \hat d_1^{N_b} \hat d_2^{N_b} (\hat c_1^\dagger)^{N_b} (\hat c_2^\dagger)^{N_b} | 0 \rangle$ over all $(2N_b)!$ Wick contractions gives the matrix permanent of the $2N_b \times 2N_b$ block matrix $\left(\begin{smallmatrix} \alpha J & \beta J \\ \tilde\beta J & \alpha^* J \end{smallmatrix}\right)$, where $J$ is the $N_b \times N_b$ all-ones matrix. Grouping contractions by the integer $k \in \{0, 1, \ldots, N_b\}$ of $\hat d_1$ operators paired with $\hat c_2^\dagger$ proceeds in three exact steps:

1. Select which $k$ of the $N_b$ copies of $\hat d_1$ pair with which $k$ of the $N_b$ copies of $\hat c_2^\dagger$ ($\binom{N_b}{k}^2$ choices) and permute those $k$ pairings ($k!$ ways), giving factor $\binom{N_b}{k}^2 k! \beta^k$.
2. Pair the remaining $N_b - k$ copies of $\hat d_1$ with $N_b - k$ of the $N_b$ copies of $\hat c_1^\dagger$ ($\binom{N_b}{N_b-k} = \binom{N_b}{k}$ choices for the target $\hat c_1^\dagger$ copies, and $(N_b-k)!$ permutations), giving factor $\binom{N_b}{k} (N_b - k)! \alpha^{N_b - k}$.
3. Partition the $N_b$ copies of $\hat d_2$ into $k$ operators pairing with the remaining $k$ copies of $\hat c_1^\dagger$ and $N_b - k$ operators pairing with the remaining $N_b - k$ copies of $\hat c_2^\dagger$, contributing $\binom{N_b}{k} k! (N_b - k)! \tilde\beta^k (\alpha^*)^{N_b - k}$.

Multiplying all combinatorial factors yields $\binom{N_b}{k}^4 [k!(N_b-k)!]^2 = (N_b!)^2 \binom{N_b}{k}^2$. Substituting Eq. (S29) ($\tilde\beta = \pm \beta^*$ for $\Theta^2 = \pm I$) therefore produces the exact permanent identity

$$
\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle
    = \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 \left(\pm 1\right)^k |\alpha|^{2(N_b - k)} |\beta|^{2k}. \tag{S30}
$$

When $\Theta^2 = +I$, every summand in Eq. (S30) is strictly non-negative for all $N_b \ge 1$, completing the proof of Theorem 1.

### III.C. Why $\Theta^2 = -I$ fails in bosonic projector QMC

Unlike grand-canonical bosonic traces [96] and fermionic Kramers determinants [75, 80], an antiunitary symmetry with $\Theta^2 = -I$ ($U^{\mathsf{T}} = -U$) fails to enforce weight positivity in BPQMC for two algebraic reasons:

1. *Single-orbital orthogonality:* For any vector $P \in \mathbb{C}^{N_{\mathrm{m}}}$ and antisymmetric $U$ ($U^{\mathsf{T}} = -U$), transposing the scalar $P^\dagger (\Theta P)$ yields

   $$
   P^\dagger (\Theta P) = \sum_{ij} P_i^* U_{ij} P_j^* = -\sum_{ij} P_j^* U_{ji} P_i^* = -P^\dagger (\Theta P) = 0, \tag{S31}
   $$

   so no vector can satisfy $P = \Theta P$.

2. *Indefinite bosonic permanents:* In Eq. (S30), $\Theta^2 = -I$ supplies the alternating factor $(-1)^k$. For $N_b = 1$, the bosonic permanent evaluates to $|\alpha|^2 - |\beta|^2$, which turns strictly negative whenever cross-orbital propagation satisfies $|\beta| > |\alpha|$, whereas the corresponding $2\times 2$ fermionic Kramers determinant evaluates to $|\alpha|^2 + |\beta|^2 \ge 0$.

Taken together, these results reveal a sharp structural contrast across quantum statistics and ensembles: fermionic auxiliary-field determinants rely on Kramers degeneracy under $\Theta^2 = -I$ [75, 80, 82], finite-temperature grand-canonical bosonic traces are protected under either $\Theta^2 = \pm I$ whenever trace convergence holds [96], and fixed-number bosonic projector permanents specifically require $\Theta^2 = +I$ so that cross-orbital contractions add constructively.

---

## IV. Exact-Diagonalization Benchmarks and Simulation Observables

To validate our algorithm, we benchmark two-flavor BPQMC against fixed-sector exact diagonalization (ED) implemented via QuSpin [141] on periodic $3\times 3$ triangular and $2\times 2\times 3$ kagome clusters across both $U_1 > 0$ ($U_2 = 0$) and $U_2 < 0$ ($U_1 = 0$) [Fig. S1]. All runs use $t = 1$, Trotter step $\Delta\tau = 0.01$, and uniform trial orbitals $P_i = 1/\sqrt{N}$ ($N_b = 2, 3, 4$). For $U_1 > 0$ ($U_2 = 0$), projection lengths $2\theta = 128$ (triangular) and $2\theta = 256$ (kagome, resolving the small-gap flat-band manifold) eliminate excited-state contamination, while for $U_2 < 0$ ($U_1 = 0$) $2\theta = 128$ achieves full ground-state convergence. Across every particle sector and interaction channel, BPQMC agrees with ED within statistical uncertainties (residual Trotter discretization offsets at $\Delta\tau = 0.01$ are $\sim 10^{-3}$).

> **FIG. S1. Exact-diagonalization validation of BPQMC.** Open-symbol BPQMC means with standard-error bars match solid-line QuSpin ED curves for per-flavor boson numbers $N_b = 2, 3, 4$ ($t = 1$, $\Delta\tau = 0.01$). (a),(b) Triangular $3\times 3$ cluster at $U_2 = 0$ ($2\theta = 128$): kinetic energy per unit cell $E_{\mathrm{kin}}/L^2$ and superfluid structure factor $S_{\mathrm{SF}}(\boldsymbol{K})$ versus $U_1/t$. (c),(d) Kagome $2\times 2\times 3$ cluster: unit-cell double occupancy $\langle \hat N_{\mathrm{dbl}}\rangle/L^2$ versus $U_1/t$ ($U_2 = 0$, $2\theta = 256$) and $E_{\mathrm{kin}}/L^2$ versus $|U_2|/t$ ($U_1 = 0$, $2\theta = 128$).

Denoting Monte Carlo averages over auxiliary fields by $\overline{\langle \cdots \rangle_\phi}$ and total site density by $\hat n_i = \hat n_{a,i} + \hat n_{b,i}$, the equal-time observables reported in Figs. 1–S3 are defined explicitly as:

$$
E_{\mathrm{kin}} = t \sum_{\langle ij \rangle} \overline{\langle \hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.} \rangle_\phi}, \qquad
    \langle \hat N_{\mathrm{dbl}} \rangle = \sum_{i=1}^{N} \overline{\langle \hat n_{a,i} \hat n_{b,i} \rangle_\phi}, \tag{S32}
$$

$$
C_{\mathrm{SF}}(\boldsymbol{r}) = \frac{1}{N} \sum_{i=1}^{N} \overline{\langle \hat a_i^\dagger \hat a_{i+\boldsymbol{r}} + \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \rangle_\phi}, \qquad
    S_{\mathrm{SF}}(\boldsymbol{k}) = \frac{1}{N^2} \sum_{i,j=1}^{N} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \overline{\langle \hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j \rangle_\phi}, \tag{S33}
$$

$$
C_{\mathrm{PSF}}(\boldsymbol{r}) = \frac{1}{N} \sum_{i=1}^{N} \overline{\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \hat a_{i+\boldsymbol{r}} \rangle_\phi}, \qquad
    S_{\mathrm{PSF}}(\boldsymbol{k}) = \frac{1}{N^2} \sum_{i,j=1}^{N} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \overline{\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle_\phi}, \tag{S34}
$$

$$
C_{\mathrm{NN}} = \frac{1}{N_b^2} \sum_{\langle ij \rangle} \overline{\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi}, \qquad
    R_{\mathcal{O}}(\boldsymbol{k}) = 1 - \frac{S_{\mathcal{O}}(\boldsymbol{k}+\delta\boldsymbol{k})}{S_{\mathcal{O}}(\boldsymbol{k})}, \tag{S35}
$$

where $\delta\boldsymbol{k}$ is the minimal reciprocal-lattice step from the ordering wave vector $\boldsymbol{k}$ (with $\boldsymbol{k} = \boldsymbol{K}$ for triangular single-particle SF and $\boldsymbol{k} = \boldsymbol{\Gamma}$ for kagome PSF). Shell-averaged radial profiles $C_{\mathrm{SF}}(r)$ and $C_{\mathrm{PSF}}(r)$ average over all pairs at minimal-image distance $r = \|\boldsymbol{r}\|_2$, and $\mathrm{IPR} = N_b^{-2}\sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}$ defines $\xi = \mathrm{IPR}^{-1/2}$ and $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$.

---

## V. Droplet Bogoliubov Theory, Kagome Collapse, and Extended Diagnostics

### V.A. Bogoliubov derivation of compressible triangular-lattice droplets

On the triangular lattice with frustrated hopping $t > 0$, the single-particle dispersion $\varepsilon_{\boldsymbol{k}} = t |1 + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_1} + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_2}|^2 - 3t$ attains its degenerate minimum $\varepsilon_{\min} = -3t$ at the zone corners $\pm\boldsymbol{K}$. In the uniform SF phase at weak $U_1$, interference between $\pm\boldsymbol{K}$ condensate amplitudes generates a weak $2\boldsymbol{K} = \boldsymbol{K}'$ density harmonic proportional to the superfluid order, while long projection ($2\theta = 1024$) confirms that no separate supersolid pocket intervenes between the uniform SF and the strong-coupling droplet phase.

Inside a self-bound droplet of linear diameter $\xi$ (area $A \sim \xi^2$) containing $N_{\mathrm{tot}} = 2N_b$ bosons at internal density $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$, the bosons condense locally around $\boldsymbol{K}$ while strong relative-density repulsion ($U_1 n_{\mathrm{eff}} \gg t$) gaps out relative fluctuations. Writing momentum-space operators relative to $\boldsymbol{K}$ via $\hat a_{\boldsymbol{K}+\boldsymbol{q}}$ and $\hat b_{\boldsymbol{K}+\boldsymbol{q}}$, the symmetric and antisymmetric combinations $\hat s_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} + \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ and $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} - \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ decouple at quadratic order around equal condensate occupations $n_a = n_b = n_{\mathrm{eff}}/2$. Expanding $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ inside the droplet core to quadratic order in $\hat d_{\boldsymbol{q}}, \hat d_{\boldsymbol{q}}^\dagger$ ($\boldsymbol{q} \neq 0$) gives

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \left[ \left(\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}}\right) \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} + U_1 n_{\mathrm{eff}} \left(\hat d_{\boldsymbol{q}}^\dagger \hat d_{-\boldsymbol{q}}^\dagger + \hat d_{\boldsymbol{q}} \hat d_{-\boldsymbol{q}}\right) + U_1 n_{\mathrm{eff}} \right], \tag{S36}
$$

where $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$ and $E_{\mathrm{uncorr}} = \sum_{\boldsymbol{q} \neq 0} U_1 n_{\mathrm{eff}} \approx U_1 N_{\mathrm{tot}}$ is the bare uncorrelated interaction cost. Grouping conjugate momentum pairs $(\boldsymbol{q}, -\boldsymbol{q})$ into $2\times 2$ blocks and applying the bosonic Bogoliubov rotation $\hat d_{\boldsymbol{q}} = u_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}} + v_{\boldsymbol{q}} \hat\gamma_{-\boldsymbol{q}}^\dagger$ with $u_{\boldsymbol{q}}^2 - v_{\boldsymbol{q}}^2 = 1$, $u_{\boldsymbol{q}}^2 + v_{\boldsymbol{q}}^2 = (\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}})/\omega_{\boldsymbol{q}}$, and $2u_{\boldsymbol{q}} v_{\boldsymbol{q}} = -2U_1 n_{\mathrm{eff}}/\omega_{\boldsymbol{q}}$ diagonalizes $\hat H_{\mathrm{Bog}}$ into quasiparticles of dispersion $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$:

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \omega_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}}^\dagger \hat\gamma_{\boldsymbol{q}} + E_{\mathrm{uncorr}} + \frac{1}{2}\sum_{\boldsymbol{q} \neq 0} \left(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right). \tag{S37}
$$

In the strong-coupling droplet regime $U_1 n_{\mathrm{eff}} \gg t \ge \epsilon_{\boldsymbol{q}}$, expanding $\omega_{\boldsymbol{q}}$ for small $\epsilon_{\boldsymbol{q}}/(U_1 n_{\mathrm{eff}})$ gives

$$
\frac{1}{2}\left(\sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right)
    = -U_1 n_{\mathrm{eff}} + \sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}} - \frac{1}{2}\epsilon_{\boldsymbol{q}} + O\!\left(\frac{\epsilon_{\boldsymbol{q}}^{3/2}}{\sqrt{U_1 n_{\mathrm{eff}}}}\right). \tag{S38}
$$

Summing over the $A \sim \xi^2$ modes supported inside the droplet cancels $E_{\mathrm{uncorr}} = U_1 N_{\mathrm{tot}}$ identically and leaves the positive confining zero-point energy

$$
E_{\mathrm{fluct}}(\xi) \sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi^2 \sqrt{t U_1 \frac{N_{\mathrm{tot}}}{\xi^2}} = \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi. \tag{S39}
$$

Balancing this linear confinement cost against the kinetic localization energy $E_{\mathrm{kin}}(\xi) \sim t N_{\mathrm{tot}}/\xi^2$ of the condensate envelope, $\frac{\mathrm{d}}{\mathrm{d}\xi}\left( c_2 t N_{\mathrm{tot}}/\xi^2 + c_1 \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi \right) = 0$, produces the compressible power-law scaling of Eq. (5):

$$
\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
    \mathrm{IPR} = \xi^{-2} \sim \left(\frac{U_1}{t}\right)^{1/3} N_{\mathrm{tot}}^{-1/3}, \qquad
    n_{\mathrm{eff}} = \frac{N_{\mathrm{tot}}}{\xi^2} \sim \left(\frac{U_1}{t}\right)^{1/3} N_{\mathrm{tot}}^{2/3}. \tag{S40}
$$

> **FIG. S2. Extended triangular-lattice droplet scaling and collapse diagnostics ($t=1$).** (a) Lattice-size independence of the droplet extent $\xi$ versus $N_{\mathrm{tot}}$, comparing $L=30$ (open symbols) with $L=60$ (filled symbols) at $U_1=5, 10$ against the $N_{\mathrm{tot}}^{1/6}$ Bogoliubov slope (dashed line). (b) Rescaled effective internal density $n_{\mathrm{eff}}(U_1/t)^{-1/3}$ versus $N_{\mathrm{tot}}$ across $L \in \{18,\ldots,60\}$ and $U_1 \in \{5,10,50,100\}$, confirming compressible $N_{\mathrm{tot}}^{2/3}$ scaling (dashed line). (c) Finite-size crossover of $R_{\mathrm{SF}}(\boldsymbol{K})$ at $n=2$ ($2\theta=512$, $\Delta\tau=0.05$, $L=12\text{--}48$). (d) Droplet extent $\xi$ versus $N_{\mathrm{tot}}$ at $U_2 = -10^{-3} U_1$ ($L=18$), showing compression into Single-Site Collapse ($\xi \to 1$) above a critical particle number.

Figure S2(a) demonstrates that for fixed $N_{\mathrm{tot}}$ and $U_1$ the droplet extent $\xi$ collapses identically between $L=30$ and $L=60$ ($\xi \ll L$), confirming a genuinely self-bound state independent of ambient lattice size, while Fig. S2(b) confirms the $n_{\mathrm{eff}} \propto N_{\mathrm{tot}}^{2/3}$ compressibility across $L \in \{18,\ldots,60\}$ and $U_1 \in \{5,10,50,100\}$. Fitting $\ln\xi = c + \alpha\ln N_{\mathrm{tot}} - \beta\ln U_1$ across converged droplet data ($\xi < 0.45L$, $N_{\mathrm{tot}} \in [10^3, 10^5]$) yields $\alpha = 0.169(2)$ ($\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.338(5)}$) at $U_1 = 50$ ($\Delta\tau = 0.001$), $\alpha = 0.178(3)$ at $U_1 = 5$, $\alpha = 0.179(4)$ at $U_1 = 10$, $\alpha = 0.181(12)$ at $U_1 = 100$, a joint multi-$U_1$ fit $\alpha = 0.178(4)$ and $\beta = 0.158(4)$, and an $L=21$ ($\Delta\tau = 0.005$, $U_1 \ge 20$) fit $\alpha = 0.169(6)$ and $\beta = 0.196(7)$, all clustering around the analytical $1/6$ scaling exponents.

This energy balance also clarifies the finite-size crossover between the Uniform SF and Superfluid Droplet regimes. Substituting $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ into $E_{\mathrm{kin}} + E_{\mathrm{fluct}}$ gives an excess droplet energy above $-3t N_{\mathrm{tot}}$ scaling as $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$, whereas a weak-coupling uniform SF ($U_1 n \ll t$) carries bare interaction cost $E_{\mathrm{SF}} \sim U_1 N_{\mathrm{tot}}$ (and in the strong-coupling uniform limit $U_1 n \gg t$, zero-point cost $L^2 \sqrt{t U_1 n} = L \sqrt{t U_1 N_{\mathrm{tot}}} > E_{\mathrm{drop}}$ whenever $\xi < L$). Comparing $E_{\mathrm{drop}}$ with $E_{\mathrm{SF}}$ and enforcing the self-bound condition $\xi \ll L$ shows that droplet formation becomes energetically favorable above $U_1 / t \sim \max(N_{\mathrm{tot}}^{-1/2},\, N_{\mathrm{tot}}/L^6)$ on a finite lattice of linear size $L$. At fixed density $n = N_{\mathrm{tot}}/L^2$, the crossover scale $U_{1,c}(L) \propto L^{-1}$ decreases systematically as system size grows, explaining the downward shift of $R_{\mathrm{SF}}(\boldsymbol{K})$ in Fig. S2(c) ($L = 12\text{--}48$) and leaving open whether a finite critical $U_{1,c} > 0$ survives or vanishes in the asymptotic $L \to \infty$ limit. Adding weak attractive $U_2 = -10^{-3} U_1$ drives droplets into single-site collapse ($\xi \to 1$) once $|U_2|N_{\mathrm{tot}}$ overcomes the kinetic scale [Fig. S2(d)].

### V.B. Kagome flat-band collapse and extended finite-size diagnostics

On the kagome lattice with $t > 0$, diagonalizing the three-sublattice hopping matrix yields two dispersive bands above a strictly dispersionless lowest band at $\varepsilon_{\min} = -2t$ [114]. A normalized compact localized eigenstate (CLS) occupying the six perimeter sites of one hexagon with alternating amplitudes $\psi_m = (-1)^m / \sqrt{6}$ ($m = 1,\ldots,6$) cancels hopping onto every exterior triangle identically, satisfying $\hat H_0 |\psi_{\mathrm{hex}}\rangle = -2t |\psi_{\mathrm{hex}}\rangle$ with $\mathrm{IPR} = 1/6$ and $C_{\mathrm{NN}} = 1/6$. Condensing all $N_{\mathrm{tot}}$ bosons into one six-site CLS minimizes kinetic energy while concentrating density onto six sites to suppress relative-density fluctuations, stabilizing hexagonal collapse above weak-coupling PSF.

> **FIG. S3. Extended kagome-lattice finite-size, finite-$N_b$, and $U_2$ diagnostics ($t=1$).** (a) Dilute filling $n = 1/18$ finite-size crossover of $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ for $L=6\text{--}36$. (b) Nearest-neighbor correlation $C_{\mathrm{NN}}$ versus filling $n$ at $L=12$ for $U_1 \in \{1,10,100,1000\}$, illustrating the small-$N_b$ cluster peak ($C_{\mathrm{NN}} > 1/6$) relaxing onto the $C_{\mathrm{NN}} = 1/6$ hexagonal CLS plateau (dashed line) before entering the high-$n$ sampling-stiffness regime. (c) Downward shift of the PSF boundary $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ at $n=2$ ($L=12$) with increasing attractive $|U_2|/U_1$. (d) Cut along $U_1 = 0.1$ at $n=2$ ($L=12$) tracking $\mathrm{IPR}$ and $C_{\mathrm{NN}}$ from Hexagonal Collapse ($1/6$) to Single-Site Collapse ($\mathrm{IPR} \to 1$, $C_{\mathrm{NN}} \to 0$).

Figure S3 summarizes the extended kagome diagnostics supporting Figs. 2 and 3. Even at dilute filling $n = 1/18$ [Fig. S3(a)], $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ sharpens cleanly with increasing $L = 6\text{--}36$ from PSF to Hexagonal Collapse. Across filling $n$ at $L=12$ [Fig. S3(b)], small particle numbers ($N_b \lesssim 27\text{--}36$) temporarily favor tighter few-site clustering ($C_{\mathrm{NN}} > 1/6$) before locking squarely onto the $C_{\mathrm{NN}} = 1/6$ CLS plateau over nearly three decades in filling. The drop at $n \ge 10^3, U_1 \ge 10$ reflects slow relaxation from the uniform trial state under fixed-step local updates ($\tau_{\mathrm{int}} \sim 10^3\text{--}10^4$), whereas at moderate $U_1 \le 1$ finite-size scans up to $L=48$ confirm genuine high-$n$ PSF [Fig. 2(e) inset]. Turning on attractive $U_2 < 0$ shifts the PSF boundary downward [Fig. S3(c)] and drives Hexagonal Collapse into Single-Site Collapse ($\mathrm{IPR} \to 1$, $C_{\mathrm{NN}} \to 0$) [Fig. S3(d)].
