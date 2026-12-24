# Canonical Notation & Legacy Cross-Reference

All manuscript prose (`main.tex`, `SM.tex`), figures, and public documentation
in `BPQMC-paper` and `BPQMC` adhere strictly to the canonical notation below.

## Canonical Hamiltonian

For two bosonic flavors $\hat a_i, \hat b_i$ ($\hat n_{a,i} = \hat a_i^\dagger \hat a_i$,
$\hat n_{b,i} = \hat b_i^\dagger \hat b_i$) on a lattice with $N$ sites and
$N_b$ bosons per flavor ($N_a = N_b$ in TRS-paired rank-2 states; total boson
number $N_{\mathrm{tot}} = 2 N_b$, total filling $n = N_{\mathrm{tot}} / N$):

$$\hat H = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2,$$

where:

- $t > 0$ is frustrated nearest-neighbor hopping on the triangular and kagome lattices (`RT = +1.0` in the Fortran kernel).
- $U_1 \ge 0$ is the repulsive relative-density interaction $(\hat n_{a,i} - \hat n_{b,i})^2$ (HS coupling $\alpha_1 = \mathrm{i}\sqrt{2\Delta\tau U_1}$).
- $U_2 \le 0$ is the attractive total-density interaction $(\hat n_{a,i} + \hat n_{b,i})^2$ (HS coupling $\alpha_2 = \sqrt{-2\Delta\tau U_2}$).

## Legacy-to-Canonical Mapping Table

Earlier internal slides, legacy Fortran inputs (`paramC_sets.txt`), and
historical dataset directory names used swapped labels `RU1`/`RU2` (and in
some slide headers printed `-t` despite using `RT = +1.0`). When reading raw
data or legacy materials, always apply this mapping:

| Physical Term / Role | Legacy Code / Old Slides / Directory Names | Canonical `BPQMC` & `BPQMC-paper` |
|---|---|---|
| $(\hat n_{a,i} - \hat n_{b,i})^2$ coupling ($\ge 0$) | `RU2`, $U_2^{\mathrm{old}} \ge 0$, `U2map` dirs | **`U1`** ($U_1 \ge 0$) |
| $(\hat n_{a,i} + \hat n_{b,i})^2$ coupling ($\le 0$) | `RU1`, $U_1^{\mathrm{old}} \le 0$, `U1` subdirs | **`U2`** ($U_2 \le 0$) |
| Coupling ratio on 2D phase diagrams | $-U_1^{\mathrm{old}} / U_2^{\mathrm{old}}$ | **$|U_2| / U_1 = -U_2 / U_1$** |
| Hopping sign on triangular/kagome | Code `RT = +1.0` (some old slides printed `-t`) | **$t > 0$** (frustrated hopping) |
| Flavor operators vs. BAFQMC | $\hat b_i, \hat c_i$ in `BAFQMC` (`arXiv:2610.31541`) | $\hat a_i, \hat b_i$ in `BPQMC` |
