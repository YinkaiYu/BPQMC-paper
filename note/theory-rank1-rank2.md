# Bosonic Projector QMC (BPQMC): Exact Derivations for Rank-1, Rank-2, and TRS Sign-Free Criteria

This note synthesizes the full mathematical derivations from the handwritten formulation notes, the antiunitary time-reversal symmetry (TRS) proof notes, and the production solver implementation, standardized to **canonical `U1`/`U2` notation** and **standard KaTeX-compatible LaTeX**.

---

## 1. Canonical Model and Hubbard-Stratonovich Decoupling

### 1.1 Canonical Hamiltonian

Consider a two-flavor Bose-Hubbard system on a lattice of $N_{\mathrm{site}}$ sites ($N_{\mathrm{site}} = L^2$ for triangular, $N_{\mathrm{site}} = 3 L^2$ for kagome) with bosonic annihilation operators $\hat{a}_i, \hat{b}_i$ and number operators $\hat{n}_{a,i} = \hat{a}_i^\dagger \hat{a}_i$, $\hat{n}_{b,i} = \hat{b}_i^\dagger \hat{b}_i$:

$$\hat{H} = \hat{H}_0 + \hat{H}_{\mathrm{int}},$$

$$\hat{H}_0 = t \sum_{\langle i, j \rangle} \left( \hat{a}_i^\dagger \hat{a}_j + \hat{b}_i^\dagger \hat{b}_j + \mathrm{h.c.} \right),$$

$$\hat{H}_{\mathrm{int}} = U_1 \sum_i \left(\hat{n}_{a,i} - \hat{n}_{b,i}\right)^2 + U_2 \sum_i \left(\hat{n}_{a,i} + \hat{n}_{b,i}\right)^2,$$

where $t > 0$ (frustrated hopping on triangular and kagome lattices), $U_1 \ge 0$ (repulsive relative-density interaction), and $U_2 \le 0$ (attractive total-density interaction). Each flavor has fixed particle number $N_a = N_b = N_b^{\mathrm{fl}}$ (denoted $N_b$ per flavor below, with total particle number $N = 2 N_b$).

> **Legacy-to-canonical mapping:** Historical notes, HPC sweep directories, and the pre-refactor solver labeled $(\hat{n}_a + \hat{n}_b)^2$ as `RU1` ($U_1^{\mathrm{old}} \le 0$) and $(\hat{n}_a - \hat{n}_b)^2$ as `RU2` ($U_2^{\mathrm{old}} \ge 0$). In canonical notation everywhere in `BPQMC` and `BPQMC-paper`, **`U1` ($\ge 0$) couples to $(\hat{n}_a - \hat{n}_b)^2$** and **`U2` ($\le 0$) couples to $(\hat{n}_a + \hat{n}_b)^2$**.

### 1.2 Trotter Decomposition and Gaussian HS Transformation

Projecting a trial state $|\Phi_T\rangle$ by total imaginary time $2\theta = N_\tau \Delta\tau$ gives

$$e^{-2\theta \hat{H}} = \prod_{\ell=1}^{N_\tau} e^{-\Delta\tau \hat{H}}, \qquad e^{-\Delta\tau \hat{H}} = e^{-\frac{1}{2}\Delta\tau \hat{H}_0} e^{-\Delta\tau \hat{H}_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat{H}_0} + \mathcal{O}(\Delta\tau^3).$$

Using the exact Gaussian integral

$$e^{-\Delta\tau \lambda \hat{O}^2} = \frac{1}{\sqrt{2\pi}} \int_{-\infty}^{\infty} \mathrm{d}\phi \, e^{-\frac{1}{2}\phi^2 + \alpha \phi \hat{O}}, \qquad \alpha^2 = -2 \Delta\tau \lambda,$$

at each site $i$ and imaginary-time slice $\ell$:

1. For the $U_1 \ge 0$ channel with $\hat{O}_{1,i} = \hat{n}_{a,i} - \hat{n}_{b,i}$:

   $$\alpha_1 = \mathrm{i}\sqrt{2\Delta\tau U_1},$$

   giving $+\alpha_1 \phi_{1,i,\ell} \hat{n}_{a,i} - \alpha_1 \phi_{1,i,\ell} \hat{n}_{b,i} = \alpha_1 \phi_{1,i,\ell} \hat{n}_{a,i} + (\alpha_1 \phi_{1,i,\ell})^* \hat{n}_{b,i}$.

2. For the $U_2 \le 0$ channel with $\hat{O}_{2,i} = \hat{n}_{a,i} + \hat{n}_{b,i}$:

   $$\alpha_2 = \sqrt{-2\Delta\tau U_2},$$

   giving $+\alpha_2 \phi_{2,i,\ell} \hat{n}_{a,i} + \alpha_2 \phi_{2,i,\ell} \hat{n}_{b,i}$, where $\alpha_2$ is real so $(\alpha_2 \phi_{2,i,\ell})^* = \alpha_2 \phi_{2,i,\ell}$.

For a real symmetric hopping matrix $K$ ($\hat{H}_0 = \hat{\boldsymbol{a}}^\dagger K \hat{\boldsymbol{a}} + \hat{\boldsymbol{b}}^\dagger K \hat{\boldsymbol{b}}$), the decoupled single-slice exponent matrices for flavors $a$ and $b$ are exact complex conjugates:

$$h_b(\phi_\ell) = h_a(\phi_\ell)^*, \qquad B_b(\tau_2, \tau_1) = B_a(\tau_2, \tau_1)^*.$$

---

## 2. Rank-1 Bosonic Trial State Formalism

### 2.1 Definition and Normalization

In a single-flavor rank-1 condensate trial state, all $N_b$ bosons occupy a single normalized orbital $P \in \mathbb{C}^{N_{\mathrm{site}} \times 1}$ ($\|P\|_2^2 = P^\dagger P = 1$):

$$|\Phi_T\rangle = \frac{1}{\sqrt{N_b!}} \left( \sum_{i=1}^{N_{\mathrm{site}}} \hat{a}_i^\dagger P_i \right)^{N_b} |0\rangle \equiv \frac{1}{\sqrt{N_b!}} \left( \hat{\boldsymbol{a}}^\dagger P \right)^{N_b} |0\rangle, \tag{1}$$

where $\hat{\boldsymbol{a}}^\dagger = (\hat{a}_1^\dagger, \dots, \hat{a}_{N_{\mathrm{site}}}^\dagger)$. Using $[\hat{a}_i, \hat{a}_j^\dagger] = \delta_{ij}$, the norm is

$$\langle \Phi_T | \Phi_T \rangle = \frac{1}{N_b!} \sum_{\pi \in S_{N_b}} \prod_{n=1}^{N_b} (P^\dagger P) = (P^\dagger P)^{N_b} = 1.$$

### 2.2 Closure Under Gaussian Operators

For any $N_{\mathrm{site}} \times N_{\mathrm{site}}$ matrix $T$,

$$e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger e^{-T} P\right)^{N_b} |0\rangle. \tag{2}$$

**Proof:** Define $\hat{K} = \hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}$ and $\hat{A}_i(\lambda) = e^{-\lambda \hat{K}} \hat{a}_i^\dagger e^{\lambda \hat{K}}$. Differentiating with respect to $\lambda$,

$$\frac{\mathrm{d}\hat{A}_i(\lambda)}{\mathrm{d}\lambda} = -e^{-\lambda \hat{K}} [\hat{K}, \hat{a}_i^\dagger] e^{\lambda \hat{K}}.$$

Using $[\hat{a}_j^\dagger \hat{a}_k, \hat{a}_i^\dagger] = \hat{a}_j^\dagger \delta_{ki}$, we obtain

$$[\hat{K}, \hat{a}_i^\dagger] = \sum_{j,k} T_{jk} \hat{a}_j^\dagger \delta_{ki} = \sum_j \hat{a}_j^\dagger T_{ji} = \left(\hat{\boldsymbol{a}}^\dagger T\right)_i.$$

Therefore $\frac{\mathrm{d}\hat{\boldsymbol{A}}(\lambda)}{\mathrm{d}\lambda} = -\hat{\boldsymbol{A}}(\lambda) T$ with initial condition $\hat{\boldsymbol{A}}(0) = \hat{\boldsymbol{a}}^\dagger$, yielding $\hat{\boldsymbol{A}}(\lambda) = \hat{\boldsymbol{a}}^\dagger e^{-\lambda T}$. Setting $\lambda = 1$ gives

$$e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger = \hat{\boldsymbol{a}}^\dagger e^{-T} e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}.$$

Applying this commutation identity $N_b$ times and using $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |0\rangle = |0\rangle$ yields Eq. (2).

### 2.3 Imaginary-Time Propagator and Configuration Weight

Let the single-flavor many-body imaginary-time propagator and its single-particle matrix representation be

$$\hat{U}(\tau_2, \tau_1) = e^{-\hat{\boldsymbol{a}}^\dagger h(\tau_2) \hat{\boldsymbol{a}}} \cdots e^{-\hat{\boldsymbol{a}}^\dagger h(\tau_1) \hat{\boldsymbol{a}}}, \qquad B(\tau_2, \tau_1) = e^{-h(\tau_2)} \cdots e^{-h(\tau_1)}.$$

Iterating Eq. (2) slice by slice gives $\hat{U}(2\theta, 0) |\Phi_T\rangle = \frac{1}{\sqrt{N_b!}} (\hat{\boldsymbol{a}}^\dagger B(2\theta, 0) P)^{N_b} |0\rangle$. Expanding the overlap in Fock space:

$$\begin{aligned}
\langle \Phi_T | \hat{U}(2\theta, 0) | \Phi_T \rangle
&= \frac{1}{N_b!} \langle 0 | \left( \sum_i P_i^* \hat{a}_i \right)^{N_b} \left( \sum_j \left[B(2\theta, 0) P\right]_j \hat{a}_j^\dagger \right)^{N_b} |0\rangle \\
&= \frac{1}{N_b!} \sum_{i_1 \cdots i_{N_b}} \sum_{j_1 \cdots j_{N_b}} P_{i_1}^* \cdots P_{i_{N_b}}^* \left[B(2\theta,0)P\right]_{j_1} \cdots \left[B(2\theta,0)P\right]_{j_{N_b}} \langle 0 | \hat{a}_{i_1} \cdots \hat{a}_{i_{N_b}} \hat{a}_{j_1}^\dagger \cdots \hat{a}_{j_{N_b}}^\dagger |0\rangle.
\end{aligned}$$

Since $\langle 0 | \hat{a}_{i_1} \cdots \hat{a}_{i_{N_b}} \hat{a}_{j_1}^\dagger \cdots \hat{a}_{j_{N_b}}^\dagger |0\rangle = \sum_{\pi \in S_{N_b}} \prod_{n=1}^{N_b} \delta_{i_n, j_{\pi(n)}}$, every permutation gives the identical product $[P^\dagger B(2\theta,0) P]^{N_b}$, and $|S_{N_b}| = N_b!$ cancels the prefactor:

$$P_1[\phi] \equiv e^{-\frac{1}{2}|\boldsymbol{\phi}|^2} \langle \Phi_T | \hat{U}(2\theta, 0) | \Phi_T \rangle = e^{-\frac{1}{2}|\boldsymbol{\phi}|^2} \left[ P^\dagger B(2\theta, 0) P \right]^{N_b}. \tag{3}$$

### 2.4 Equal-Time Green's Function

Define the equal-time bosonic Green's function for a fixed auxiliary-field configuration at time slice $\tau$:

$$G_{ij}(\tau) \equiv \frac{\langle \Phi_T | \hat{U}(2\theta, \tau) \hat{a}_i \hat{a}_j^\dagger \hat{U}(\tau, 0) | \Phi_T \rangle}{\langle \Phi_T | \hat{U}(2\theta, 0) | \Phi_T \rangle}.$$

Using $[\hat{a}_i, \hat{a}_j^\dagger] = \delta_{ij}$, we rewrite $\hat{a}_i \hat{a}_j^\dagger = \delta_{ij} + \hat{a}_j^\dagger \hat{a}_i$ and introduce a source $\lambda$ coupled to the rank-1 matrix $A$ whose only nonzero entry is $A_{ji} = 1$, so that $\hat{a}_j^\dagger \hat{a}_i = \hat{\boldsymbol{a}}^\dagger A \hat{\boldsymbol{a}}$:

$$\begin{aligned}
G_{ij}(\tau)
&= \delta_{ij} + \left. \frac{\partial}{\partial \lambda} \ln \langle \Phi_T | \hat{U}(2\theta, \tau) e^{\lambda \hat{\boldsymbol{a}}^\dagger A \hat{\boldsymbol{a}}} \hat{U}(\tau, 0) | \Phi_T \rangle \right|_{\lambda=0} \\
&= \delta_{ij} + \left. \frac{\partial}{\partial \lambda} \ln \left[ P^\dagger B(2\theta, \tau) e^{\lambda A} B(\tau, 0) P \right]^{N_b} \right|_{\lambda=0} \\
&= \delta_{ij} + N_b \frac{P^\dagger B(2\theta, \tau) A B(\tau, 0) P}{P^\dagger B(2\theta, 0) P} \\
&= \delta_{ij} + N_b \frac{\left[B(\tau, 0) P\right]_i \left[P^\dagger B(2\theta, \tau)\right]_j}{P^\dagger B(2\theta, 0) P}. \tag{4}
\end{aligned}$$

Introducing the normal-ordered Green's function matrix $\bar{G} \equiv G - I$, we have the rank-1 outer product

$$\bar{G}_{ij}(\tau) = N_b \frac{(P_R)_i (P_L^\dagger)_j}{P_L^\dagger P_R}, \qquad P_R(\tau) \equiv B(\tau, 0) P, \qquad P_L^\dagger(\tau) \equiv P^\dagger B(2\theta, \tau).$$

### 2.5 Fast Local Update and $\mathcal{O}(N_{\mathrm{site}}^2 N_\tau)$ Vector Propagation

Under a local auxiliary-field proposal $\phi_{f,i}(\tau) \to \phi'_{f,i}(\tau)$ at site $i$ and time $\tau$, the diagonal Hubbard-Stratonovich exponential changes by $e^{-h'_i} = (1 + \Delta_i) e^{-h_i}$, i.e., $B'(2\theta, 0) = B(2\theta, \tau)(I + \Delta) B(\tau, 0)$ where $\Delta = \operatorname{diag}(0, \dots, \Delta_i, \dots, 0)$ and $\Delta_i = e^{-(h'_i - h_i)} - 1$. The single-particle overlap ratio is

$$\begin{aligned}
r_b \equiv \frac{P^\dagger B(2\theta, \tau)(I + \Delta) B(\tau, 0) P}{P^\dagger B(2\theta, 0) P}
&= 1 + \frac{P^\dagger B(2\theta, \tau) \Delta B(\tau, 0) P}{P^\dagger B(2\theta, 0) P} \\
&= 1 + \Delta_i \frac{\left[B(\tau, 0) P\right]_i \left[P^\dagger B(2\theta, \tau)\right]_i}{P^\dagger B(2\theta, 0) P} \\
&= 1 + \frac{\Delta_i}{N_b} \left[ G_{ii}(\tau) - 1 \right] = 1 + \frac{\Delta_i}{N_b} \bar{G}_{ii}(\tau). \tag{5}
\end{aligned}$$

Hence the single-flavor weight ratio is

$$\frac{P_1[\phi']}{P_1[\phi]} = e^{-\frac{1}{2}\left({\phi'}^2 - \phi^2\right)} \left[ 1 + \frac{\Delta_i}{N_b} \bar{G}_{ii}(\tau) \right]^{N_b} \xrightarrow{N_b \gg 1} e^{-\frac{1}{2}\left({\phi'}^2 - \phi^2\right)} e^{\Delta_i \bar{G}_{ii}(\tau)}. \tag{6}$$

If one propagated $\bar{G}$, an accepted local update would transform $\bar{G}' = \frac{I + \Delta}{r_b} \bar{G}$:

$$\bar{G}' = G' - I = N_b \frac{(I + \Delta) B(\tau, 0) P P^\dagger B(2\theta, \tau)}{P^\dagger B(2\theta, \tau) (I + \Delta) B(\tau, 0) P} = \frac{N_b}{r_b} (I + \Delta) \frac{B(\tau, 0) P P^\dagger B(2\theta, \tau)}{P^\dagger B(2\theta, 0) P} = \frac{I + \Delta}{r_b} \bar{G}.$$

Crucially, because $P_R(\tau)$ and $P_L^\dagger(\tau)$ are $N_{\mathrm{site}}$-component vectors, **no $N_{\mathrm{site}} \times N_{\mathrm{site}}$ matrix $\bar{G}$ needs to be stored or updated during sweeps**. At slice $\tau$, one evaluates $\bar{G}_{ii}(\tau) = N_b (P_R)_i (P_L^\dagger)_i / (P_L^\dagger P_R)$ in $\mathcal{O}(1)$ operations per site, updates $(P_R)_i \leftarrow (1 + \Delta_i) (P_R)_i$ and `overlap` $\leftarrow$ `overlap` $+ \Delta_i (P_R)_i (P_L^\dagger)_i$ on acceptance, and propagates $P_R$ or $P_L^\dagger$ across kinetic slices via matrix-vector multiplication in $\mathcal{O}(N_{\mathrm{site}}^2)$ per slice ($\mathcal{O}(N_{\mathrm{site}}^2 N_\tau)$ per sweep), reducing complexity by a factor of $N_{\mathrm{site}}$ compared with full-matrix propagation.

### 2.6 General $n$-Body Equal-Time Observables

For any normal-ordered $n$-body expectation value in a single auxiliary-field configuration $c$:

$$\left\langle \hat{a}_{i_1}^\dagger \cdots \hat{a}_{i_n}^\dagger \hat{a}_{j_n} \cdots \hat{a}_{j_1} \right\rangle_c = \frac{N_b (N_b - 1) \cdots (N_b - n + 1)}{N_b^n} \bar{G}_{j_1 i_1} \cdots \bar{G}_{j_n i_n}. \tag{7}$$

**Proof:** Writing $|P, N_b\rangle = \frac{1}{\sqrt{N_b!}} (\hat{\boldsymbol{a}}^\dagger P)^{N_b} |0\rangle$ and using $[\hat{a}_j, (\hat{\boldsymbol{a}}^\dagger P)^{N_b}] = N_b P_j (\hat{\boldsymbol{a}}^\dagger P)^{N_b - 1}$, we obtain the exact annihilation action

$$\hat{a}_j |P, N_b\rangle = \sqrt{N_b} P_j |P, N_b - 1\rangle, \qquad \langle P, N_b | \hat{a}_i^\dagger = \langle P, N_b - 1 | P_i^* \sqrt{N_b}.$$

Applying this $n$ times on the right ($P_R$) and $n$ times on the left ($P_L$) gives

$$\begin{aligned}
\left\langle \hat{a}_{i_1}^\dagger \cdots \hat{a}_{i_n}^\dagger \hat{a}_{j_n} \cdots \hat{a}_{j_1} \right\rangle_c
&= \frac{\langle P_L, N_b | \hat{a}_{i_1}^\dagger \cdots \hat{a}_{i_n}^\dagger \hat{a}_{j_n} \cdots \hat{a}_{j_1} | P_R, N_b \rangle}{\langle P_L, N_b | P_R, N_b \rangle} \\
&= N_b (N_b - 1) \cdots (N_b - n + 1) \, (P_L^\dagger)_{i_1} \cdots (P_L^\dagger)_{i_n} (P_R)_{j_n} \cdots (P_R)_{j_1} \frac{\langle P_L, N_b - n | P_R, N_b - n \rangle}{\langle P_L, N_b | P_R, N_b \rangle} \\
&= N_b (N_b - 1) \cdots (N_b - n + 1) \frac{(P_L^\dagger)_{i_1} \cdots (P_L^\dagger)_{i_n} (P_R)_{j_n} \cdots (P_R)_{j_1}}{\left(P_L^\dagger P_R\right)^n} \\
&= \frac{N_b (N_b - 1) \cdots (N_b - n + 1)}{N_b^n} \bar{G}_{j_1 i_1} \cdots \bar{G}_{j_n i_n}.
\end{aligned}$$

Specializing Eq. (7):

- **Single-particle density matrix ($n = 1$):**

  $$\langle \hat{a}_i^\dagger \hat{a}_j \rangle_c = \bar{G}_{ji} = G_{ji} - \delta_{ij}.$$

- **Density-density correlation ($n = 2$):** using $\hat{n}_i \hat{n}_j = \hat{a}_i^\dagger \hat{a}_j^\dagger \hat{a}_j \hat{a}_i + \delta_{ij} \hat{a}_i^\dagger \hat{a}_i$,

  $$\langle \hat{n}_i \hat{n}_j \rangle_c = \frac{N_b - 1}{N_b} \bar{G}_{ii} \bar{G}_{jj} + \delta_{ij} \bar{G}_{ii}.$$

### 2.7 Numerical Stabilization

During imaginary-time propagation, the vector norms $Z_R(\tau) = \|B(\tau, 0) P\|_2$ and $Z_L(\tau) = \|P^\dagger B(2\theta, \tau)\|_2$ grow or decay exponentially with $\tau$. Defining unit-normalized vectors $\hat{P}_R(\tau) = B(\tau, 0)P / Z_R(\tau)$ and $\hat{P}_L^\dagger(\tau) = P^\dagger B(2\theta, \tau) / Z_L(\tau)$ and rescaling every `Nwrap` slices leaves all physical observables and acceptance ratios invariant because $Z_R Z_L$ cancels between numerator and denominator:

$$\bar{G}(\tau) = N_b \frac{Z_R \hat{P}_R Z_L \hat{P}_L^\dagger}{Z_L \hat{P}_L^\dagger Z_R \hat{P}_R} = N_b \frac{\hat{P}_R \hat{P}_L^\dagger}{\hat{P}_L^\dagger \hat{P}_R}.$$

In the Fortran solver, local update ratios also use `clog1p(z)` ($\ln(1+z)$ via Taylor series for $|z| < 10^{-6}$) and $\exp(N_b \ln r_b)$ rather than $(1+z)^{N_b}$ directly, preventing catastrophic cancellation and overflow at $N_b \sim 10^2\text{--}10^8$.

---

## 3. Two-Flavor Trial States and General TRS Sign-Free Criteria

### 3.1 Two-Flavor Trial State Constructions

For two bosonic flavors $\hat{a}_i, \hat{b}_i$ with $B_b = B_a^*$:

1. **Construction 1 (symmetrized rank-1 state with $2N_b$ bosons):**

   $$|\Phi_T^{(1)}\rangle = \frac{1}{\sqrt{(2N_b)! \, 2^{2N_b}}} \left( \sum_i \hat{a}_i^\dagger P_i + \sum_i \hat{b}_i^\dagger P_i^* \right)^{2N_b} |0\rangle.$$

   Its sampling weight is proportional to

   $$P[\phi] \propto e^{-\frac{1}{2}|\boldsymbol{\phi}|^2} \left[ P^\dagger B_a(2\theta, 0) P + \left(P^\dagger B_a(2\theta, 0) P\right)^* \right]^{2N_b} \ge 0,$$

   which is real and nonnegative because the bracket is real and raised to an even power $2N_b$. Here $\langle \hat{a}_i^\dagger \hat{b}_j \rangle_c$ can be nonzero in individual configurations even if the Hamiltonian conserves $N_a - N_b$, which can slow convergence when $N_a$ and $N_b$ are separately conserved.

2. **Construction 2 (flavor-factorized rank-2 product state — used in production):**

   $$|\Phi_T\rangle = \frac{1}{\sqrt{N_b!}} \left( \sum_i \hat{a}_i^\dagger P_i \right)^{N_b} |0\rangle \otimes \frac{1}{\sqrt{N_b!}} \left( \sum_i \hat{b}_i^\dagger P_i^* \right)^{N_b} |0\rangle.$$

   Because $N_a = N_b$ are fixed separately, $\langle \hat{a}_i^\dagger \hat{b}_j \rangle_c = 0$ in every configuration, $\langle \hat{b}_i^\dagger \hat{b}_j \rangle_c = \langle \hat{a}_i^\dagger \hat{a}_j \rangle_c^* = (\bar{G}_{ji})^*$, and the sampling weight is a manifest modulus square for **all** $N_b \ge 1$:

   $$W(\phi) = e^{-\frac{1}{2}|\boldsymbol{\phi}|^2} \left( \left[ P^\dagger B_a(2\theta, 0) P \right]^{N_b} \right) \left( \left[ P^\dagger B_a(2\theta, 0) P \right]^{N_b} \right)^* = e^{-\frac{1}{2}|\boldsymbol{\phi}|^2} \left| P^\dagger B_a(2\theta, 0) P \right|^{2N_b} \ge 0.$$

### 3.2 Why $\Theta^2 = -I$ Fails for Bosonic Rank-1 and Rank-2 States

In fermionic AFQMC and grand-canonical BAFQMC, an antiunitary time-reversal symmetry $\Theta^2 = -I$ guarantees $\det(I - \mathcal{B}) \ge 0$ via Kramers pairing of eigenvalues. In bosonic projector QMC, $\Theta^2 = -I$ **fails** for two fundamental algebraic reasons:

1. **Rank-1 orthogonality obstruction ($\Theta^2 = -I$):** For any single-particle vector $|P\rangle$ and any antiunitary operator $\Theta$ satisfying $\Theta^2 = -I$, antiunitarity ($\langle \Theta u | \Theta v \rangle = \langle v | u \rangle = \langle u | v \rangle^*$) implies

   $$\langle P | \Theta P \rangle = \langle \Theta (\Theta P) | \Theta P \rangle^* = \langle \Theta^2 P | \Theta P \rangle = -\langle P | \Theta P \rangle \implies \langle P | \Theta P \rangle = 0.$$

   (For example, with $\Theta = \mathrm{i}\sigma_y K$ and $|P\rangle = (u, v)^\mathsf{T}$, $|\Theta P\rangle = (v^*, -u^*)^\mathsf{T}$, so $\langle P | \Theta P \rangle = u^* v^* - v^* u^* = 0$.) Thus one cannot build a $\Theta$-invariant rank-1 trial state when $\Theta^2 = -I$.

2. **Permanent indefiniteness ($\Theta^2 = -I$):** Even for a rank-2 trial state built from a Kramers pair $(|P\rangle, |\Theta P\rangle)$, the bosonic overlap involves the matrix **permanent** rather than determinant. For a $2\times 2$ $\Theta$-symmetric block $\begin{pmatrix} a & b \\ -b^* & a^* \end{pmatrix}$ ($\Theta = \mathrm{i}\sigma_y K$),

   $$\det \begin{pmatrix} a & b \\ -b^* & a^* \end{pmatrix} = |a|^2 + |b|^2 \ge 0 \quad (\text{fermions}), \qquad \operatorname{per} \begin{pmatrix} a & b \\ -b^* & a^* \end{pmatrix} = |a|^2 - |b|^2 \quad (\text{bosons, indefinite}).$$

   Hence $\Theta^2 = -I$ does not guarantee nonnegative weights in BPQMC.

### 3.3 General $\Theta^2 = +I$ Sign-Free Criteria

In contrast, an antiunitary symmetry with $\Theta^2 = +I$ produces nonnegative weights in both rank-1 and general cross-flavor-coupled rank-2 BPQMC:

#### Theorem A (Rank-1 with $\Theta^2 = +I$ and Even $N_b$)
Suppose $\Theta = U K$ ($U$ unitary, $K$ complex conjugation) satisfies $\Theta^2 = U U^* = I$, $\Theta h_\ell(\phi) \Theta^{-1} = h_\ell(\phi)$ (i.e., $U h_\ell(\phi)^* U^\dagger = h_\ell(\phi)$ for every slice $\ell$), and $\Theta |P\rangle = |P\rangle$ ($U P^* = P$). Then

$$U B(2\theta, 0)^* U^\dagger = B(2\theta, 0),$$

and

$$\left( P^\dagger B P \right)^* = P^\mathsf{T} B^* P^* = \left( U P^* \right)^\dagger \left( U B^* U^\dagger \right) \left( U P^* \right) = P^\dagger B P \in \mathbb{R}.$$

Consequently, for every **even** particle number $N_b = 2m$ ($m \in \mathbb{Z}_{\ge 1}$), the rank-1 configuration weight satisfies

$$P_1[\phi] = e^{-\frac{1}{2}|\boldsymbol{\phi}|^2} \left[ P^\dagger B(2\theta, 0) P \right]^{2m} \ge 0.$$

*(Physical application: single-flavor attractive Bose-Hubbard models with $U_2 \le 0$ and $U_1 = 0$ at even $N_b$, or basis-chosen $\Theta = K$.)*

#### Theorem B (General Rank-2 Permanent with $\Theta^2 = +I$)
Now allow arbitrary cross-flavor couplings in the HS-decoupled propagator $B(2\theta, 0)$ (so $B$ is a $2N_{\mathrm{site}} \times 2N_{\mathrm{site}}$ matrix acting on both flavors $\sigma \in \{\uparrow, \downarrow\}$). Take an orthonormal rank-2 product trial state with $N_b$ bosons in each orbital ($\langle P_\uparrow | P_\downarrow \rangle = 0$, $\|P_\sigma\|_2 = 1$):

$$|\Phi_T\rangle = \frac{1}{\sqrt{N_b!}} \left( \sum_i \hat{b}_{i\uparrow}^\dagger P_{i\uparrow} \right)^{N_b} |0\rangle \otimes \frac{1}{\sqrt{N_b!}} \left( \sum_i \hat{b}_{i\downarrow}^\dagger P_{i\downarrow} \right)^{N_b} |0\rangle.$$

Define the $2\times 2$ orbital matrix $M_{\sigma\sigma'} = P_\sigma^\dagger B_{\sigma\sigma'}(2\theta, 0) P_{\sigma'}$. Expanding the many-body overlap over Fock-space permutations gives

$$\langle \Phi_T | \hat{U}(2\theta, 0) | \Phi_T \rangle = \frac{1}{(N_b!)^2} \operatorname{per} \begin{pmatrix} M_{\uparrow\uparrow} \mathbf{1}_{N_b \times N_b} & M_{\uparrow\downarrow} \mathbf{1}_{N_b \times N_b} \\ M_{\downarrow\uparrow} \mathbf{1}_{N_b \times N_b} & M_{\downarrow\downarrow} \mathbf{1}_{N_b \times N_b} \end{pmatrix},$$

where $\mathbf{1}_{N_b \times N_b}$ is the $N_b \times N_b$ all-ones matrix. Grouping permutations by the number $k \in \{0, 1, \dots, N_b\}$ of top-$N_b$ rows matched to the $\downarrow$ column block (giving $\binom{N_b}{k}$ row-assignment choices, $\binom{N_b}{k}$ column-assignment choices, and $(N_b!)^2$ within-block permutations that cancel $\frac{1}{(N_b!)^2}$):

$$\langle \Phi_T | \hat{U}(2\theta, 0) | \Phi_T \rangle = \sum_{k=0}^{N_b} \binom{N_b}{k}^2 \left(M_{\uparrow\uparrow} M_{\downarrow\downarrow}\right)^{N_b - k} \left(M_{\uparrow\downarrow} M_{\downarrow\uparrow}\right)^k.$$

**Sufficient sign-free condition:** If every slice propagator preserves an antiunitary symmetry $\Theta$ with $\Theta^2 = +I$ ($\Theta B_\ell \Theta^{-1} = B_\ell$, hence $\Theta B(2\theta,0) \Theta^{-1} = B(2\theta,0)$) and the two orthonormal trial orbitals are TRS partners ($P_\downarrow = \Theta P_\uparrow$, $P_\uparrow = \Theta P_\downarrow$), then antiunitarity gives

$$\langle \Theta P_\sigma | B | \Theta P_{\sigma'} \rangle = \langle P_\sigma | B | P_{\sigma'} \rangle^* \implies M_{\downarrow\downarrow} = M_{\uparrow\uparrow}^*, \qquad M_{\downarrow\uparrow} = M_{\uparrow\downarrow}^*.$$

Substituting into the permanent expansion yields an explicit sum of nonnegative squares for **all** $N_b \ge 1$:

$$\langle \Phi_T | \hat{U}(2\theta, 0) | \Phi_T \rangle = \sum_{k=0}^{N_b} \binom{N_b}{k}^2 \left|M_{\uparrow\uparrow}\right|^{2(N_b - k)} \left|M_{\uparrow\downarrow}\right|^{2k} \ge 0.$$

When the HS-decoupled propagator has no cross-flavor term ($M_{\uparrow\downarrow} = M_{\downarrow\uparrow} = 0$), only the $k=0$ term survives and this reduces directly to $|M_{\uparrow\uparrow}|^{2N_b} = |P^\dagger B_a(2\theta,0) P|^{2N_b}$.
