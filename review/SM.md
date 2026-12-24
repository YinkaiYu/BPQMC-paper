# Supplemental Material: Sign-Problem-Free Bosonic Projector Quantum Monte Carlo

*Synchronized KaTeX review mirror of [`SM.tex`](../SM.tex) with diff highlights against `initial` (`none`). Canonical edits are applied to `SM.tex` and refreshed via `scripts/sync-review.py`.*

**Authors:** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**Diff highlight vs `initial` (`none`):** blue box = changed (98 blocks), plain text = unchanged (0 blocks).

---

## Review Map

- I. Model, Hubbard-Stratonovich Decoupling, and Notation Conventions $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- II. Rank-1 and Rank-2 Trial-State Algebra $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - II.A. Closure under one-body Gaussian propagators $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - II.B. Equal-time Green's function and normal-ordered observables $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - II.C. Fast local Metropolis ratio and rank-1 update $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - II.D. Rank-2 trial-state constructions $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- III. Time-Reversal Symmetry Proofs for Weights and Bosonic Permanents $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - III.A. Rank-1 states under time-reversal symmetry $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - III.B. General rank-2 states and bosonic permanents $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- IV. Local-Update Algorithm, Vector Stabilization, and Observables
  - IV.A. Imaginary-time sweep and vector stabilization $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - IV.B. Equal-time observables $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
- V. Droplet Scaling Derivation and Extended Phase-Diagram Analysis
  - V.A. Bogoliubov theory of compressible triangular-lattice droplets $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$
  - V.B. Kagome flat-band hexagonal eigenstate and finite-particle crossover $\colorbox{#DBEAFE}{\textcolor{#1E40AF}{\textsf{\small CHANGED}}}$

---

## I. Model, Hubbard-Stratonovich Decoupling, and Notation Conventions

> [!NOTE]
> This section establishes the canonical Hamiltonian and the Hubbard-Stratonovich (HS) decoupling used throughout the algorithm.
>
> Consider two bosonic flavors $\hat a_i$ and $\hat b_i$ on a lattice of $N$ sites, with local number operators $\hat n_{a,i} = \hat a_i^\dagger \hat a_i$ and $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$ satisfying canonical commutation relations $[\hat a_i, \hat a_j^\dagger] = [\hat b_i, \hat b_j^\dagger] = \delta_{ij}$ and $[\hat a_i, \hat b_j^\dagger] = 0$. Working in a fixed particle-number sector with $N_a = N_b$ bosons per flavor ($N_{\mathrm{tot}} = 2N_b$ bosons total, filling $n = N_{\mathrm{tot}}/N$), the canonical Hamiltonian is
>
> $$
> \hat H = \hat H_0 + \hat H_{\mathrm{int}}, \qquad
>     \hat H_0 = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right), \qquad
>     \hat H_{\mathrm{int}} = U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2, \tag{S1}
> $$
>
> where $t > 0$ is frustrated nearest-neighbor hopping on the triangular or kagome lattice, $U_1 \ge 0$ is the repulsive relative-density coupling, and $U_2 \le 0$ is the attractive total-density coupling.
>
> Discretize the total imaginary-time projection interval $2\theta = L_\tau \Delta\tau$ into $L_\tau$ slices of step $\Delta\tau$. Simulations employ the symmetric second-order Trotter-Suzuki factorization
>
> $$
> e^{-2\theta \hat H} = \prod_{\ell=1}^{L_\tau} e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0} + O(\Delta\tau^2), \tag{S2}
> $$
>
> where $e^{-\Delta\tau \hat H_{\mathrm{int}}} = \prod_{i=1}^{N} e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2}$, leaving residual Trotter discretization errors of order $O(\Delta\tau^2)$ in expectation values (or $O(\Delta\tau)$ in first-order factorization) [25, 55]. At each site $i$ and time slice $\ell$, the Gaussian identities
>
> $$
> e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} = \int \frac{\mathrm{d}\phi_{1,i\ell}}{\sqrt{2\pi}}\, e^{-\frac{1}{2}\phi_{1,i\ell}^2 + \mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}(\hat n_{a,i} - \hat n_{b,i})}, \qquad (U_1 \ge 0), \tag{S3}
> $$
>
> $$
> e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2} = \int \frac{\mathrm{d}\phi_{2,i\ell}}{\sqrt{2\pi}}\, e^{-\frac{1}{2}\phi_{2,i\ell}^2 + \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}(\hat n_{a,i} + \hat n_{b,i})}, \qquad (U_2 \le 0), \tag{S4}
> $$
>
> decouple the quartic interactions into real auxiliary fields $\phi_{1,i\ell}$ and $\phi_{2,i\ell}$ coupled to one-body density operators. Defining the $N\times N$ single-particle kinetic matrix $T_{ij} = \Delta\tau t$ for nearest neighbors $\langle ij \rangle$ and diagonal auxiliary-field potentials
>
> $$
> V_{ii}(\phi_\ell) = -\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell} - \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}, \tag{S5}
> $$
>
> the flavor-$a$ slice propagator is $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} e^{-\hat{\boldsymbol{a}}^\dagger V(\phi_\ell) \hat{\boldsymbol{a}}}$, while the flavor-$b$ slice propagator carries potential $V^*(\phi_\ell)$ because $\phi_{1,i\ell}$ couples with opposite sign $-\mathrm{i}\sqrt{2\Delta\tau U_1}$ and $\phi_{2,i\ell}$ couples with the same real sign. Table S1 summarizes the two interaction channels and their single-particle HS couplings.
>
> **TABLE.** Interaction channels and Hubbard-Stratonovich couplings in Eq. (S1).

---

## II. Rank-1 and Rank-2 Trial-State Algebra

> [!NOTE]
> This section provides complete, self-contained derivations of every algebraic identity behind rank-1 and rank-2 BPQMC.

### II.A. Closure under one-body Gaussian propagators

> [!NOTE]
> Let $P = (P_1, \ldots, P_N)^{\mathsf{T}} \in \mathbb{C}^N$ be a single-particle column vector, and define the normalized ($P^\dagger P = 1$) rank-1 $N_b$-boson state
>
> $$
> |\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle,
>     \qquad \hat{\boldsymbol{a}}^\dagger P \equiv \sum_{i=1}^N \hat a_i^\dagger P_i. \tag{S6}
> $$
>
> We verify directly that $|\Phi_T^{(1)}(P)\rangle$ has unit norm when $P^\dagger P = 1$. Expanding the $N_b$-fold product yields
>
> $$
> \langle \Phi_T^{(1)}(P) | \Phi_T^{(1)}(P) \rangle
>     = \frac{1}{N_b!} \sum_{i_1,\ldots,i_{N_b}=1}^N \sum_{j_1,\ldots,j_{N_b}=1}^N P_{i_1}^* \cdots P_{i_{N_b}}^* P_{j_1} \cdots P_{j_{N_b}} \langle 0 | \hat a_{i_1} \cdots \hat a_{i_{N_b}} \hat a_{j_1}^\dagger \cdots \hat a_{j_{N_b}}^\dagger |0\rangle. \tag{S7}
> $$
>
> By bosonic Wick contraction against the vacuum $|0\rangle$, the matrix element $\langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle$ equals $\sum_{\pi \in S_{N_b}} \prod_{m=1}^{N_b} \delta_{i_m, j_{\pi(m)}}$, where $S_{N_b}$ is the symmetric group of $N_b!$ permutations. Every permutation $\pi$ gives the identical sum $\prod_{m=1}^{N_b} (\sum_i P_i^* P_i) = (P^\dagger P)^{N_b}$, so summing over all $N_b!$ permutations cancels $1/N_b!$ and leaves $(P^\dagger P)^{N_b} = 1$. By the same contraction, the overlap of two distinct rank-1 states with vectors $P_L$ and $P_R$ is
>
> $$
> \langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
>     = \frac{1}{N_b!} \sum_{\pi \in S_{N_b}} \prod_{m=1}^{N_b} \left(\sum_{i=1}^N (P_L^*)_i (P_R)_i\right)
>     = \left(P_L^\dagger P_R\right)^{N_b}. \tag{S8}
> $$
>
> Next, consider a general one-body operator $\hat H_{\mathrm{1b}} = \hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}} = \sum_{jk} \hat a_j^\dagger T_{jk} \hat a_k$ with an arbitrary $N\times N$ complex matrix $T$. Define the similarity-transformed row vector of creation operators $A(\lambda) \equiv e^{-\lambda \hat H_{\mathrm{1b}}} \hat{\boldsymbol{a}}^\dagger e^{\lambda \hat H_{\mathrm{1b}}}$. Differentiating with respect to $\lambda$ gives
>
> $$
> \frac{\mathrm{d}}{\mathrm{d}\lambda} A_i(\lambda)
>     = - e^{-\lambda \hat H_{\mathrm{1b}}} [\hat H_{\mathrm{1b}}, \hat a_i^\dagger] e^{\lambda \hat H_{\mathrm{1b}}}. \tag{S9}
> $$
>
> Evaluating the commutator explicitly,
>
> $$
> [\hat H_{\mathrm{1b}}, \hat a_i^\dagger]
>     = \sum_{j,k=1}^N T_{jk} \left[\hat a_j^\dagger \hat a_k, \hat a_i^\dagger\right]
>     = \sum_{j,k=1}^N T_{jk} \hat a_j^\dagger \delta_{ki}
>     = \sum_{j=1}^N \hat a_j^\dagger T_{ji}
>     = \left(\hat{\boldsymbol{a}}^\dagger T\right)_i, \tag{S10}
> $$
>
> we obtain the linear matrix differential equation $\frac{\mathrm{d}}{\mathrm{d}\lambda} A(\lambda) = - A(\lambda) T$ with initial condition $A(0) = \hat{\boldsymbol{a}}^\dagger$. Its unique solution at $\lambda = 1$ is $A(1) = \hat{\boldsymbol{a}}^\dagger e^{-T}$, or equivalently
>
> $$
> e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger
>     = \hat{\boldsymbol{a}}^\dagger e^{-T} e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}. \tag{S11}
> $$
>
> Applying $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ to $|\Phi_T^{(1)}(P)\rangle$ and commuting it past each of the $N_b$ factors $(\hat{\boldsymbol{a}}^\dagger P)$ until it reaches the vacuum ($e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}|0\rangle = |0\rangle$) yields
>
> $$
> e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
>     = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger e^{-T} P\right)^{N_b} |0\rangle
>     = |\Phi_T^{(1)}(e^{-T} P)\rangle. \tag{S12}
> $$
>
> Iterating Eq. (S12) across every slice of the propagator $\hat U(\tau_2, \tau_1) = \prod_{\ell} e^{-\hat{\boldsymbol{a}}^\dagger h_\ell(\phi_\ell) \hat{\boldsymbol{a}}}$ produces the single-particle propagation matrix $\mathcal{B}(\tau_2,\tau_1) = \prod_{\ell} e^{-h_\ell(\phi_\ell)}$. Setting $P_R(\tau) = \mathcal{B}(\tau,0)P$ and $P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau)$ and using Eq. (S8) yields the configuration overlap Eq. (5):
>
> $$
> \langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
>     = \langle \Phi_T^{(1)}(P_L(\tau)) | \Phi_T^{(1)}(P_R(\tau)) \rangle
>     = \left[P_L^\dagger(\tau) P_R(\tau)\right]^{N_b}
>     = \left[P^\dagger \mathcal{B}(2\theta,0) P\right]^{N_b}. \tag{S13}
> $$

### II.B. Equal-time Green's function and normal-ordered observables

> [!NOTE]
> At imaginary time $\tau$ and fixed auxiliary-field configuration $\phi$, define the equal-time Green's function
>
> $$
> G_{ij}(\tau) \equiv \langle \hat a_i \hat a_j^\dagger \rangle_\phi
>     = \frac{\langle \Phi_T^{(1)} | \hat U(2\theta,\tau) \hat a_i \hat a_j^\dagger \hat U(\tau,0) | \Phi_T^{(1)} \rangle}{\langle \Phi_T^{(1)} | \hat U(2\theta,0) | \Phi_T^{(1)} \rangle}
>     = \delta_{ij} + \frac{\langle \Phi_T^{(1)} | \hat U(2\theta,\tau) \hat a_j^\dagger \hat a_i \hat U(\tau,0) | \Phi_T^{(1)} \rangle}{\langle \Phi_T^{(1)} | \hat U(2\theta,0) | \Phi_T^{(1)} \rangle}. \tag{S14}
> $$
>
> To evaluate the second term, introduce the $N\times N$ source matrix $E^{(ji)}$ whose only nonzero entry is $E^{(ji)}_{ji} = 1$, so $\hat{\boldsymbol{a}}^\dagger E^{(ji)} \hat{\boldsymbol{a}} = \hat a_j^\dagger \hat a_i$. Using a source parameter $\lambda$, we differentiate the perturbed overlap at $\lambda = 0$:
>
> $$
> \begin{aligned}
> G_{ij}(\tau) - \delta_{ij}
>     &= \left.\frac{\partial}{\partial \lambda} \ln \langle \Phi_T^{(1)} | \hat U(2\theta,\tau) e^{\lambda \hat a_j^\dagger \hat a_i} \hat U(\tau,0) | \Phi_T^{(1)} \rangle \right|_{\lambda=0} \\
> &= \left.\frac{\partial}{\partial \lambda} \ln \left( \left[ P^\dagger \mathcal{B}(2\theta,\tau) e^{\lambda E^{(ji)}} \mathcal{B}(\tau,0) P \right]^{N_b} \right) \right|_{\lambda=0} \\
> &= N_b \frac{P^\dagger \mathcal{B}(2\theta,\tau) E^{(ji)} \mathcal{B}(\tau,0) P}{P^\dagger \mathcal{B}(2\theta,\tau) \mathcal{B}(\tau,0) P}
>     = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)} \equiv \overline{G}_{ij}(\tau),
> \end{aligned} \tag{S15}
> $$
>
> which is Eq. (6) of the main text.
>
> Higher normal-ordered $n$-body expectation values follow immediately from the bosonic ladder action on rank-1 states. Because $[\hat a_j, (\hat{\boldsymbol{a}}^\dagger P)^{N_b}] = N_b P_j (\hat{\boldsymbol{a}}^\dagger P)^{N_b-1}$ and $\hat a_j |0\rangle = 0$, we have
>
> $$
> \hat a_j |\Phi_T^{(1)}(P, N_b)\rangle = \sqrt{N_b}\, P_j |\Phi_T^{(1)}(P, N_b-1)\rangle,
>     \qquad
>     \langle \Phi_T^{(1)}(P, N_b)| \hat a_i^\dagger = \langle \Phi_T^{(1)}(P, N_b-1)| P_i^* \sqrt{N_b}, \tag{S16}
> $$
>
> where we denote the particle-number dependence explicitly as $|\Phi_T^{(1)}(P, N_b)\rangle$. Applying these ladder relations $n$ times to the right and $n$ times to the left for any $n \le N_b$ yields
>
> $$
> \begin{aligned}
> \langle \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} \rangle_\phi
>     &= \frac{\langle \Phi_T^{(1)}(P_L, N_b) | \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} | \Phi_T^{(1)}(P_R, N_b) \rangle}{\langle \Phi_T^{(1)}(P_L, N_b) | \Phi_T^{(1)}(P_R, N_b) \rangle} \\
> &= N_b(N_b-1)\cdots(N_b-n+1)\, (P_L^\dagger)_{i_1}\cdots (P_L^\dagger)_{i_n} (P_R)_{j_n}\cdots (P_R)_{j_1} \frac{(P_L^\dagger P_R)^{N_b - n}}{(P_L^\dagger P_R)^{N_b}} \\
> &= \frac{N_b(N_b-1)\cdots(N_b-n+1)}{N_b^n}\, \overline{G}_{j_1 i_1} \cdots \overline{G}_{j_n i_n}.
> \end{aligned} \tag{S17}
> $$
>
> For $n=1$, Eq. (S17) recovers $\langle \hat a_i^\dagger \hat a_j \rangle_\phi = \overline{G}_{ji}$. For $n=2$ density-density correlations, moving $\hat a_i \hat a_j^\dagger$ into normal order gives
>
> $$
> \langle \hat n_i \hat n_j \rangle_\phi
>     = \langle \hat a_i^\dagger \hat a_j^\dagger \hat a_j \hat a_i \rangle_\phi + \delta_{ij} \langle \hat a_i^\dagger \hat a_i \rangle_\phi
>     = \frac{N_b - 1}{N_b} \overline{G}_{ii} \overline{G}_{jj} + \delta_{ij} \overline{G}_{ii}. \tag{S18}
> $$

### II.C. Fast local Metropolis ratio and rank-1 update

> [!NOTE]
> Suppose a local Monte Carlo proposal modifies a single onsite field at site $i$ and slice $\tau$, changing the local diagonal slice factor from $e^{-h_i}$ to $e^{-h_i'} = (1 + \Delta_i) e^{-h_i}$ with $\Delta_i = e^{-(h_i' - h_i)} - 1$. Defining the $N\times N$ matrix $\Delta$ with a single nonzero diagonal entry $\Delta_{ii} = \Delta_i$, the updated scalar overlap ratio is
>
> $$
> r_b \equiv \frac{P^\dagger \mathcal{B}(2\theta,\tau) (I_N + \Delta) \mathcal{B}(\tau,0) P}{P^\dagger \mathcal{B}(2\theta,\tau) \mathcal{B}(\tau,0) P}
>     = 1 + \frac{[P_L^\dagger(\tau)]_i \Delta_i [P_R(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)}
>     = 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau), \tag{S19}
> $$
>
> so the rank-1 configuration overlap changes by $r_b^{N_b}$ and the rank-2 conjugate product overlap changes by $|r_b|^{2N_b}$. Notice that only the single component $[P_R(\tau)]_i$ changes under the update, $[P_R'(\tau)]_i = (1+\Delta_i)[P_R(\tau)]_i$, and the scalar overlap updates in $O(1)$ operations as $(P_L^\dagger P_R)' = P_L^\dagger P_R + \Delta_i [P_L^\dagger(\tau)]_i [P_R(\tau)]_i$. Equivalently, the matrix $\overline{G}$ updates by simple rank-1 scaling $\overline{G}' = \frac{I_N + \Delta}{r_b} \overline{G}$, while in practice the solver stores only the two $N$-component vectors $P_R(\tau)$ and $P_L^\dagger(\tau)$ and reconstructs $\overline{G}$ solely at measurement slices.

### II.D. Rank-2 trial-state constructions

> [!NOTE]
> For two bosonic flavors $\hat a_i, \hat b_i$, two natural rank-2 extensions arise.
>
> First, for Hamiltonians that conserve each flavor number separately ($N_a = N_b$), we form the conjugate product state
>
> $$
> |\Phi_T^{(2)}(P)\rangle = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle. \tag{S20}
> $$
>
> When the decoupled propagators satisfy $\mathcal{B}_b = \mathcal{B}_a^*$, the configuration overlap factorizes into
>
> $$
> \langle \Phi_T^{(2)}(P) | \hat U(2\theta,0) | \Phi_T^{(2)}(P) \rangle
>     = \left[P^\dagger \mathcal{B}_a(2\theta,0) P\right]^{N_b} \left(\left[P^\dagger \mathcal{B}_a(2\theta,0) P\right]^{N_b}\right)^*
>     = \left| P^\dagger \mathcal{B}_a(2\theta,0) P \right|^{2N_b} \ge 0. \tag{S21}
> $$
>
> Inside a single field configuration, the single-particle Green's functions satisfy $\langle \hat a_i^\dagger \hat a_j \rangle_\phi = \overline{G}_{ji} = \langle \hat b_i^\dagger \hat b_j \rangle_\phi^*$ and $\langle \hat a_i^\dagger \hat b_j \rangle_\phi = 0$, while cross-flavor density correlators factorize as $\langle \hat n_{a,i} \hat n_{b,j} \rangle_\phi = \overline{G}_{ii} \overline{G}_{jj}^*$.
>
> Second, for models containing explicit cross-flavor hopping, the total-number rank-1 state
>
> $$
> |\tilde\Phi_T(P)\rangle = \frac{1}{\sqrt{(2N_b)!}} \left(\hat{\boldsymbol{a}}^\dagger P + \hat{\boldsymbol{b}}^\dagger P^*\right)^{2N_b} |0\rangle \tag{S22}
> $$
>
> admits nonzero single-configuration cross-flavor averages $\langle \hat a_i^\dagger \hat b_j \rangle_\phi$, while reducing to the real non-negative weight $[P^\dagger \mathcal{B}_a P + (P^\dagger \mathcal{B}_a P)^*]^{2N_b} \ge 0$ when cross-flavor hopping vanishes.

---

## III. Time-Reversal Symmetry Proofs for Weights and Bosonic Permanents

> [!NOTE]
> Here we present the complete proofs of Theorem 1 for both rank-1 overlaps and general rank-2 bosonic permanents under antiunitary time-reversal symmetry $\Theta = U \mathcal{K}$, where $U$ is unitary ($U^\dagger U = I$) and $\mathcal{K}$ is complex conjugation. Because $\Theta^2 = U U^* = \pm I$ and $U^\dagger = U^{-1}$, multiplying $\Theta^2 = \pm I$ by $U^{\mathsf{T}}$ gives $U = \pm U^{\mathsf{T}}$, so $U^{\mathsf{T}} = U$ for $\Theta^2 = +I$ and $U^{\mathsf{T}} = -U$ for $\Theta^2 = -I$.

### III.A. Rank-1 states under time-reversal symmetry

> [!NOTE]
> Suppose every decoupled slice propagator commutes with $\Theta$, meaning $U \mathcal{B}^* U^\dagger = \mathcal{B}$ (equivalently $\mathcal{B}^* = U^\dagger \mathcal{B} U$).
>
> When $\Theta^2 = -I$ ($U^{\mathsf{T}} = -U$), any single-particle vector $P$ satisfies
>
> $$
> P^\dagger (\Theta P) = P^\dagger U P^* = \sum_{ij} P_i^* U_{ij} P_j^* = - \sum_{ij} P_j^* U_{ji} P_i^* = - P^\dagger (\Theta P) = 0. \tag{S23}
> $$
>
> Thus $\Theta P$ is strictly orthogonal to $P$, so a single rank-1 state cannot satisfy $P = \Theta P$.
>
> When $\Theta^2 = +I$ ($U^{\mathsf{T}} = U$) and the trial vector is chosen $\Theta$-invariant ($P = \Theta P = U P^*$, so $P^* = U^\dagger P$ and $P^{\mathsf{T}} = P^\dagger U$), we obtain
>
> $$
> \left(P^\dagger \mathcal{B} P\right)^*
>     = P^{\mathsf{T}} \mathcal{B}^* P^*
>     = \left(P^\dagger U\right) \left(U^\dagger \mathcal{B} U\right) \left(U^\dagger P\right)
>     = P^\dagger \mathcal{B} P \in \mathbb{R}. \tag{S24}
> $$
>
> Because $P^\dagger \mathcal{B}(2\theta,0) P$ is strictly real for every field configuration $\phi$, taking an even boson number $N_b \in 2\mathbb{Z}_{\ge 0}$ yields $[P^\dagger \mathcal{B}(2\theta,0) P]^{N_b} \ge 0$, proving the rank-1 statement of Theorem 1.

### III.B. General rank-2 states and bosonic permanents

> [!NOTE]
> Now consider a general $N_{\mathrm{m}}$-mode bosonic system (such as two flavors coupled by arbitrary $\Theta$-invariant cross-flavor terms) with propagator $\hat U(2\theta,0)$ whose single-particle matrix $\mathcal{B} \equiv \mathcal{B}(2\theta,0)$ commutes with $\Theta = U \mathcal{K}$ ($U \mathcal{B}^* U^\dagger = \mathcal{B}$). While evaluating permanents of general matrices is computationally intractable in the worst case [62], restricting to a rank-2 trial state pairing an arbitrary vector $P_1$ ($P_1^\dagger P_1 = 1$) with its TRS partner $P_2 = \Theta P_1 = U P_1^*$,
>
> $$
> |\Phi_T^{(2)}(P_1, P_2)\rangle = \mathcal{N} \left(\hat{\boldsymbol{\psi}}^\dagger P_1\right)^{N_b} \left(\hat{\boldsymbol{\psi}}^\dagger P_2\right)^{N_b} |0\rangle, \tag{S25}
> $$
>
> with real normalization constant $\mathcal{N} > 0$. Using $P_2 = U P_1^*$, define the four single-particle overlap scalars
>
> $$
> \alpha \equiv P_1^\dagger \mathcal{B} P_1, \qquad
>     \tilde\alpha \equiv P_2^\dagger \mathcal{B} P_2, \qquad
>     \beta \equiv P_1^\dagger \mathcal{B} P_2, \qquad
>     \tilde\beta \equiv P_2^\dagger \mathcal{B} P_1. \tag{S26}
> $$
>
> Using $\mathcal{B}^* = U^\dagger \mathcal{B} U$ and $U^\dagger U = I$, we evaluate $\tilde\alpha$ and $\tilde\beta$ directly:
>
> $$
> \tilde\alpha = (P_1^{\mathsf{T}} U^\dagger) \mathcal{B} (U P_1^*) = P_1^{\mathsf{T}} \mathcal{B}^* P_1^* = \left(P_1^\dagger \mathcal{B} P_1\right)^* = \alpha^*, \tag{S27}
> $$
>
> and for the off-diagonal cross-overlap,
>
> $$
> \beta^* = \left(P_1^\dagger \mathcal{B} U P_1^*\right)^* = P_1^{\mathsf{T}} \mathcal{B}^* U^* P_1 = P_1^{\mathsf{T}} \left(U^\dagger \mathcal{B} U\right) U^* P_1. \tag{S28}
> $$
>
> Since $U U^* = \pm I$ for $\Theta^2 = \pm I$, this identity immediately yields
>
> $$
> \beta^* = \pm P_1^{\mathsf{T}} U^\dagger \mathcal{B} P_1 = \pm P_2^\dagger \mathcal{B} P_1 = \pm \tilde\beta \qquad (\Theta^2 = \pm I). \tag{S29}
> $$
>
> We now evaluate the $2N_b$-boson overlap $\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle$ by exact bosonic Wick contraction. Defining creation operators $\hat c_1^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_1)$, $\hat c_2^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_2)$ and annihilation operators $\hat d_1 = P_1^\dagger \hat{\boldsymbol{\psi}}$, $\hat d_2 = P_2^\dagger \hat{\boldsymbol{\psi}}$, their commutators are precisely $[\hat d_1, \hat c_1^\dagger] = \alpha$, $[\hat d_1, \hat c_2^\dagger] = \beta$, $[\hat d_2, \hat c_1^\dagger] = \tilde\beta$, and $[\hat d_2, \hat c_2^\dagger] = \alpha^*$. Expanding $\langle 0 | \hat d_1^{N_b} \hat d_2^{N_b} (\hat c_1^\dagger)^{N_b} (\hat c_2^\dagger)^{N_b} | 0 \rangle$ over all $(2N_b)!$ contractions equals the permanent of the $2N_b\times 2N_b$ block matrix $\left(\begin{smallmatrix} \alpha J & \beta J \\ \tilde\beta J & \alpha^* J \end{smallmatrix}\right)$, where $J$ is the $N_b\times N_b$ all-ones matrix. Grouping contractions by the integer $k \in \{0, 1, \ldots, N_b\}$ of $\hat d_1$ operators paired with $\hat c_2^\dagger$ proceeds in three exact steps. First, there are $\binom{N_b}{k}$ ways to select which $k$ copies of $\hat d_1$ pair with $\hat c_2^\dagger$, $\binom{N_b}{k}$ ways to select the target $k$ copies of $\hat c_2^\dagger$, and $k!$ permutations among them. Second, the remaining $N_b - k$ copies of $\hat d_1$ must pair with $N_b - k$ copies of $\hat c_1^\dagger$, giving $\binom{N_b}{N_b-k} (N_b-k)! = \binom{N_b}{k}(N_b-k)!$ choices. Third, the $N_b$ copies of $\hat d_2$ divide into $k$ operators pairing with the remaining $k$ copies of $\hat c_1^\dagger$ and $N_b - k$ operators pairing with the remaining $N_b - k$ copies of $\hat c_2^\dagger$, contributing $\binom{N_b}{k} k! (N_b - k)!$ contractions. Multiplying all factors together gives $\binom{N_b}{k}^4 [k!(N_b-k)!]^2 = (N_b!)^2 \binom{N_b}{k}^2$. Substituting Eq. (S29) ($\tilde\beta = \pm \beta^*$ for $\Theta^2 = \pm I$) therefore yields the exact permanent formula
>
> $$
> \langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle
>     = \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 \left(\pm 1\right)^k |\alpha|^{2(N_b - k)} |\beta|^{2k}. \tag{S30}
> $$
>
> When $\Theta^2 = +I$, every term in Eq. (S30) is strictly non-negative, proving the rank-2 permanent statement of Theorem 1 for every $N_b \ge 1$ even when cross-flavor couplings make $\beta \neq 0$. By contrast, when $\Theta^2 = -I$, the $(-1)^k$ sign turns the $N_b = 1$ permanent into $|\alpha|^2 - |\beta|^2$, which becomes negative whenever $|\beta| > |\alpha|$, whereas the fermionic determinant of the same $2\times 2$ Kramers block equals $|\alpha|^2 + |\beta|^2 \ge 0$.

---

## IV. Local-Update Algorithm, Vector Stabilization, and Observables

### IV.A. Imaginary-time sweep and vector stabilization

> [!NOTE]
> In production simulations using the conjugate rank-2 product state Eq. (S20), the solver maintains only the two $N$-component vectors $P_R(\tau) = \mathcal{B}_a(\tau,0)P$ and $P_L^\dagger(\tau) = P^\dagger \mathcal{B}_a(2\theta,\tau)$ together with a wrap stack of normalized checkpoints every $N_{\mathrm{wrap}}$ slices (typically $N_{\mathrm{wrap}} = 5$–$10$). During imaginary-time propagation, exponential growth or decay of vector norms is removed by periodic $L_2$ normalization:
>
> $$
> \tilde P_R(\tau) = \frac{P_R(\tau)}{\|P_R(\tau)\|_2}, \qquad
>     \tilde P_L^\dagger(\tau) = \frac{P_L^\dagger(\tau)}{\|P_L^\dagger(\tau)\|_2}. \tag{S31}
> $$
>
> Because the normalization factors $\|P_R\|_2$ and $\|P_L\|_2$ cancel identically between numerator and denominator in both the Green's function Eq. (S15) and the local Metropolis ratio Eq. (S19), the exact configuration weights and observable estimators are unaffected while floating-point overflow is eliminated. Each full forward-and-backward sweep updates all $N$ sites across $L_\tau$ slices with $O(N_{\mathrm{bond}} N)$ operations per kinetic propagation step (or $O(N^2)$ for dense one-body operators) and $O(1)$ operations per local field update, giving total sweep scaling $O(L_\tau N^2)$ without $N\times N$ matrix inversions.

### IV.B. Equal-time observables

> [!NOTE]
> At measurement slices near the symmetric midpoint $\tau \approx \theta$, the rank-1 Green's function matrix $\overline{G}_{ij} = N_b \tilde P_{R,i} \tilde P_{L,j}^\dagger / (\tilde P_L^\dagger \tilde P_R)$ is reconstructed once per measurement via an outer product, yielding flavor-$a$ correlations $\langle \hat a_i^\dagger \hat a_j \rangle_\phi = \overline{G}_{ji}$ and flavor-$b$ correlations $\langle \hat b_i^\dagger \hat b_j \rangle_\phi = \overline{G}_{ji}^*$. Letting $\hat n_i = \hat n_{a,i} + \hat n_{b,i}$ denote the total site occupation and $\overline{\langle \cdots \rangle_\phi}$ the Monte Carlo average over auxiliary-field configurations, the physical observables reported in the main text are:
>
> $$
> \mathrm{IPR} = \frac{1}{N_b^2} \sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}, \qquad
>     \overline{\mathrm{IPR}} = \frac{1}{N_b^2} \sum_i \overline{\langle \hat n_{a,i} \rangle_\phi^2}, \qquad
>     \xi = \mathrm{IPR}^{-1/2}, \quad \overline{\xi} = \overline{\mathrm{IPR}}^{-1/2}, \tag{S32}
> $$
>
> $$
> C_{\mathrm{SF}}(\boldsymbol{r}) = \frac{1}{N} \sum_i \overline{\langle \hat a_i^\dagger \hat a_{i+\boldsymbol{r}} + \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \rangle_\phi}, \qquad
>     S_{\mathrm{SF}}(\boldsymbol{k}) = \frac{1}{N} \sum_{\boldsymbol{r}} e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{r}} C_{\mathrm{SF}}(\boldsymbol{r}), \tag{S33}
> $$
>
> $$
> C_{\mathrm{PSF}}(\boldsymbol{r}) = \frac{1}{N} \sum_i \overline{\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \hat a_{i+\boldsymbol{r}} \rangle_\phi}, \qquad
>     S_{\mathrm{PSF}}(\boldsymbol{k}) = \frac{1}{N} \sum_{\boldsymbol{r}} e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{r}} C_{\mathrm{PSF}}(\boldsymbol{r}), \tag{S34}
> $$
>
> $$
> C_{\mathrm{DW}}(\boldsymbol{r}) = \frac{1}{N} \sum_i \overline{\langle (\hat n_i - n)(\hat n_{i+\boldsymbol{r}} - n) \rangle_\phi}, \qquad
>     S_{\mathrm{DW}}(\boldsymbol{k}) = \frac{1}{N} \sum_{\boldsymbol{r}} e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{r}} C_{\mathrm{DW}}(\boldsymbol{r}), \tag{S35}
> $$
>
> with shell-averaged radial profiles $C_{\mathrm{SF}}(r)$ and $C_{\mathrm{PSF}}(r)$ obtained by averaging $C_{\mathrm{SF}}(\boldsymbol{r})$ and $C_{\mathrm{PSF}}(\boldsymbol{r})$ over sites at minimal-image distance $r = \|\boldsymbol{r}\|_2$, and unit-cell double occupancy $\langle \hat N_{\mathrm{dbl}} \rangle / L^2 = L^{-2}\sum_{i=1}^{N}\overline{\langle \hat n_{a,i}\hat n_{b,i}\rangle_\phi}$. We also monitor the correlation-length ratio $R_{\mathcal{O}}(\boldsymbol{k}) = 1 - S_{\mathcal{O}}(\boldsymbol{k} + \delta\boldsymbol{k}) / S_{\mathcal{O}}(\boldsymbol{k})$ (where $\delta\boldsymbol{k}$ is the minimal reciprocal-lattice step from the ordering wave vector $\boldsymbol{k}$) and the kagome nearest-neighbor density correlation $C_{\mathrm{NN}} = N_b^{-2} \sum_{\langle ij \rangle} \overline{\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi}$, which takes characteristic plateau values $C_{\mathrm{NN}} \approx 1/6$ in six-site hexagonal collapse and $C_{\mathrm{NN}} \approx 0$ in single-site collapse. In dilute fillings $n \ll 1$, subtracting the onsite bosonic shot-noise contribution in $\overline{\mathrm{IPR}}$ cleanly isolates spatial density inhomogeneity from single-site occupation variance.

---

## V. Droplet Scaling Derivation and Extended Phase-Diagram Analysis

### V.A. Bogoliubov theory of compressible triangular-lattice droplets

> [!NOTE]
> We derive the power-law droplet scaling Eq. (13) on the triangular lattice at $U_2 = 0$, $U_1 > 0$. Consider a self-bound droplet of linear diameter $\xi$ (area $A \sim \xi^2$ lattice sites) containing $N_{\mathrm{tot}} = 2N_b$ bosons at internal density $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2 \gg 1$. Locally inside the droplet, the bosons condense into the frustrated band minimum $\boldsymbol{K}$ ($\varepsilon_{\boldsymbol{K}} = -3t$). Writing the relative-density operator in momentum space relative to $\boldsymbol{K}$ via $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} - \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$, the interaction $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ expands in the Bogoliubov approximation around $n_a = n_b = n_{\mathrm{eff}}/2$ as
>
> $$
> \hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \left[ \left(\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}}\right) \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} + U_1 n_{\mathrm{eff}} \left(\hat d_{\boldsymbol{q}}^\dagger \hat d_{-\boldsymbol{q}}^\dagger + \hat d_{\boldsymbol{q}} \hat d_{-\boldsymbol{q}}\right) + U_1 n_{\mathrm{eff}} \right], \tag{S36}
> $$
>
> where $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$ is the excitation energy above the band minimum. Note that the bare uncorrelated expectation value ($\langle \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} \rangle = 0$) is $E_{\mathrm{uncorr}} = \sum_{\boldsymbol{q} \neq 0} U_1 n_{\mathrm{eff}} \approx U_1 N_{\mathrm{tot}}$. Diagonalizing $\hat H_{\mathrm{Bog}}$ via a standard Bogoliubov transformation yields the gapped relative-density spectrum $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$ and ground-state energy
>
> $$
> E_{\mathrm{Bog}} = E_{\mathrm{uncorr}} + \frac{1}{2} \sum_{\boldsymbol{q} \neq 0} \left( \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}} \right). \tag{S37}
> $$
>
> In the strong-coupling droplet regime $U_1 n_{\mathrm{eff}} \gg t \ge \epsilon_{\boldsymbol{q}}$ across the Brillouin zone, expanding the square root gives
>
> $$
> \frac{1}{2}\left(\sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right)
>     = -U_1 n_{\mathrm{eff}} + \sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}} - \frac{1}{2}\epsilon_{\boldsymbol{q}} + O\!\left(\frac{\epsilon_{\boldsymbol{q}}^{3/2}}{\sqrt{U_1 n_{\mathrm{eff}}}}\right). \tag{S38}
> $$
>
> Summing over the $A \sim \xi^2$ modes localized inside the droplet, the leading $-U_1 n_{\mathrm{eff}}$ term cancels the bare interaction energy $E_{\mathrm{uncorr}} = U_1 N_{\mathrm{tot}}$, reflecting local number locking $\hat n_{a,i} \approx \hat n_{b,i}$ induced by quantum fluctuations. The first subleading term is positive and scales as
>
> $$
> E_{\mathrm{fluct}}(\xi) \sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi^2 \sqrt{t U_1 \frac{N_{\mathrm{tot}}}{\xi^2}} = \sqrt{t U_1 N_{\mathrm{tot}}}\, \xi, \tag{S39}
> $$
>
> which grows linearly with droplet diameter $\xi$ and acts as an effective confining pressure. Balancing this confining energy against the kinetic envelope energy $E_{\mathrm{kin}}(\xi) \sim t N_{\mathrm{tot}} / \xi^2$ required to localize $N_{\mathrm{tot}}$ bosons within radius $\xi$,
>
> $$
> \frac{\mathrm{d}}{\mathrm{d}\xi}\left( c_2 \frac{t N_{\mathrm{tot}}}{\xi^2} + c_1 \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi \right) = 0, \tag{S40}
> $$
>
> produces the universal power-law scaling
>
> $$
> \xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
>     \mathrm{IPR} \sim \xi^{-2} \sim N_{\mathrm{tot}}^{-1/3}, \qquad
>     n_{\mathrm{eff}} = \frac{N_{\mathrm{tot}}}{\xi^2} \sim N_{\mathrm{tot}}^{2/3}, \tag{S41}
> $$
>
> demonstrating that the droplet is compressible ($n_{\mathrm{eff}}$ grows indefinitely with $N_{\mathrm{tot}}$) and independent of the ambient lattice size $L$. Table S2 summarizes empirical log-linear regressions $\ln \xi = c + \alpha \ln N_{\mathrm{tot}} - \beta \ln U_1$ across converged local-update droplet datasets ($\xi < 0.45 L$). At fine Trotter step $\Delta\tau = 0.001$ and $U_1 = 50$, the fitted exponent $\alpha = 0.1689 \pm 0.0024$ ($\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.3379 \pm 0.0048}$) agrees closely with $1/6$, while the joint multi-$U_1$ fit across $L \in \{18,\ldots,60\}$ gives $\alpha = 0.1782 \pm 0.0040$ and $\beta = 0.1584 \pm 0.0042$.
>
> **TABLE.** Empirical power-law droplet scaling fits $\xi \propto N_{\mathrm{tot}}^{\alpha} U_1^{-\beta}$ ($\xi < 0.45L$) compared with the Bogoliubov prediction $\alpha = \beta = 1/6$.

### V.B. Kagome flat-band hexagonal eigenstate and finite-particle crossover

> [!NOTE]
> On the kagome lattice with $t > 0$, the hopping matrix on each unit cell of three sublattices ($A, B, C$) produces three bands: two dispersive bands and one completely flat lowest band at $\varepsilon_{\min} = -2t$ [65], favoring pair superfluidity [66] at weak coupling. A normalized compact localized eigenstate (CLS) supported on the six sites of a single hexagon with alternating amplitudes $\psi_m = (-1)^m / \sqrt{6}$ ($m=1,\ldots,6$) satisfies exact destructive interference on every exterior site connected to the hexagon, because each exterior site touches two adjacent hexagon vertices carrying opposite signs $+1$ and $-1$. Consequently, $\hat H_0 |\psi_{\mathrm{hex}}\rangle = -2t |\psi_{\mathrm{hex}}\rangle$ exactly, with $\mathrm{IPR}_{\mathrm{hex}} = \sum_{m=1}^6 (1/6)^2 = 1/6$ and nearest-neighbor correlation $C_{\mathrm{NN}} = 1/6$. At large $U_1$ and $U_2 = 0$, placing all bosons into this six-site CLS minimizes the kinetic energy at $-2t N_{\mathrm{tot}}$ while concentrating density onto six sites to maximize local pair-locking and interaction energy savings. At small per-flavor boson numbers ($N_b \lesssim 27\text{--}36$ at $U_1 = 20$, i.e., $N_{\mathrm{tot}} \lesssim 54\text{--}72$), discrete Fock-state localization briefly favors an even tighter finite-size cluster ($C_{\mathrm{NN}} > 1/6$), which disappears systematically in favor of the $\mathrm{IPR} \approx 1/6$ hexagonal collapse as $L$ and $N_{\mathrm{tot}}$ increase toward the macroscopic regime. At moderate couplings $U_1 \le 1$, uniform PSF extends deep into high filling ($n \sim 2\times 10^4$, confirmed up to $L=48$ with $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \approx 0.97\text{--}0.99$ and long-range $C_{\mathrm{PSF}}(r_{\max}) \sim n^2$). By contrast, in the high-density strong-coupling regime ($n \ge 10^3$, $U_1 \ge 10$) of the $L=12$ sweep, fixed-step local Metropolis proposals experience strong autocorrelation stiffness ($\tau_{\mathrm{int}} \sim 10^3\text{--}10^4$, acceptance $< 0.1$), making the vertical $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})=0.5$ boundary there a sampling-stiffness crossover. Turning on $U_2 < 0$ directly lowers the energy of concentrating all $N_{\mathrm{tot}}$ bosons onto one site by $U_2 N_{\mathrm{tot}}^2$, driving a sharp transition to single-site collapse ($\mathrm{IPR} \approx 1$, $C_{\mathrm{NN}} \approx 0$) once $|U_2| N_{\mathrm{tot}}$ exceeds the kinetic and hexagonal energy difference.
