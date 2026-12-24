# 补充材料：无符号问题的玻色子投影量子蒙特卡洛

*与 [`SM.tex`](../SM.tex) 同步的 KaTeX 中文审阅镜像。规范修改将合入 `SM.tex` 并通过 `scripts/sync-review.py` 刷新。*

**作者：** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**基线：** initial — 干净基线 — 零差异高亮。

---

## 审阅导览

- I. Hubbard-Stratonovich 解耦与对称 Trotter 结构
  - I.A. 对称二阶 Trotter-Suzuki 分解
  - I.B. 高斯 Hubbard-Stratonovich 恒等式
- II. 定粒子数乘积试探态与矢量算法
  - II.A. 归一化与双态交叠
  - II.B. 单体高斯演化算符下的代数封闭性
  - II.C. 等时格林函数、$n$ 体关联函数与散粒噪声估计量
  - II.D. 快速局域更新与矢量数值稳定化
  - II.E. 双味试探态
- III. 时间反演对称性证明与玻色积和式
  - III.A. $\Theta^2 = +I$ 下的单轨道试探态
  - III.B. $\Theta^2 = +I$ 下的双轨道玻色积和式
  - III.C. 为何 $\Theta^2 = -I$ 在玻色子投影 QMC 中失效
- IV. 精确对角化基准检验与模拟观测量
- V. 液滴 Bogoliubov 理论、Kagome 塌缩与扩展诊断
  - V.A. 可压缩三角晶格液滴的 Bogoliubov 推导
  - V.B. Kagome 平带塌缩与扩展有限尺寸诊断

---

## I. Hubbard-Stratonovich 解耦与对称 Trotter 结构

本补充材料采用与正文完全一致的符号体系，提供逐步骤的理论推导、数值基准校验以及扩展有限尺寸诊断。我们首先建立规范的双味哈密顿量，验证二阶虚时离散化精度，并推导将两类相互作用通道解耦为单体算符的高斯 Hubbard-Stratonovich（HS）恒等式。

考虑置于 $N$ 格点晶格（三角晶格上 $N = L^2$，kagome 晶格上 $N = 3L^2$）上的双味玻色子 $\hat a_i$ 与 $\hat b_i$，其局域粒子数算符为 $\hat n_{a,i} = \hat a_i^\dagger \hat a_i$ 与 $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$，满足对易关系 $[\hat a_i, \hat a_j^\dagger] = [\hat b_i, \hat b_j^\dagger] = \delta_{ij}$ 与 $[\hat a_i, \hat b_j^\dagger] = 0$。在每味粒子数固定为 $N_a = N_b$ 的粒子数扇区（总粒子数 $N_{\mathrm{tot}} = 2N_b$，总填充数 $n = N_{\mathrm{tot}}/N$）下，正文式 (5) 的哈密顿量分解为二次型跃迁部分与在位相互作用部分：

$$
\hat H = \hat H_0 + \hat H_{\mathrm{int}}, \qquad
    \hat H_0 = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right), \qquad
    \hat H_{\mathrm{int}} = U_1 \sum_{i=1}^{N} \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_{i=1}^{N} \left(\hat n_{a,i} + \hat n_{b,i}\right)^2, \tag{S1}
$$

其中 $t > 0$ 为阻挫最近邻跃迁振幅，$U_1 \ge 0$ 为排斥性的相对密度耦合，$U_2 \le 0$ 为吸引性的总密度耦合。

### I.A. 对称二阶 Trotter-Suzuki 分解

为了将试探波函数演化总虚时长度 $2\theta = N_\tau \Delta\tau$，我们将投影区间等分为 $N_\tau$ 个宽度为 $\Delta\tau$ 的时间切片。利用 Baker-Campbell-Hausdorff 级数展开对称乘积 $e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0}$，可以直接验证 $\Delta\tau^2$ 阶误差项完全相消：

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

将 $N_\tau = 2\theta/\Delta\tau$ 个切片相乘，累积的全局离散化误差为 $N_\tau \Delta\tau^3 = O(\Delta\tau^2)$ 阶 [72, 99]：

$$
e^{-2\theta \hat H}
    = \prod_{\ell=1}^{N_\tau} \left( e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0} \right) + O(\Delta\tau^2). \tag{S3}
$$

由于所有在位粒子数算符 $\hat n_{a,i}$ 与 $\hat n_{b,i}$ 跨越不同格点与味道均相互对易，相互作用切片可以精确因子化为各个局域格点因子的乘积：

$$
e^{-\Delta\tau \hat H_{\mathrm{int}}}
    = \prod_{i=1}^{N} e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2}. \tag{S4}
$$

### I.B. 高斯 Hubbard-Stratonovich 恒等式

每个四次方格点因子都可以通过引入实高斯辅助场的线性耦合加以解耦 [66, 67]。由于 $\hat O_\gamma = \hat n_{a,i} \mp \hat n_{b,i}$ 具有整数本征值且与标量对易，我们在指数上直接配方即可求得高斯积分：

$$
\int_{-\infty}^{\infty} \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\, e^{-\frac{1}{2}\phi^2 + \alpha_\gamma \phi \hat O_\gamma}
    = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2} \int_{-\infty}^{\infty} \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\, e^{-\frac{1}{2}(\phi - \alpha_\gamma \hat O_\gamma)^2}
    = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2}, \tag{S5}
$$

其中高斯积分围道平移 $\phi \to \phi + \alpha_\gamma \hat O_\gamma$ 因 $e^{-z^2/2}$ 的解析性而对任意复系数 $\alpha_\gamma \in \mathbb{C}$ 均严格成立。令 $\frac{1}{2}\alpha_\gamma^2 = -\Delta\tau g_\gamma$，即可为式 (S1) 中的两个物理相互作用道确定各自对应的实辅助场解耦分支：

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

在式 (S6) 中，排斥耦合 $U_1 \ge 0$ 在 $a$ 味上产生虚数耦合 $+\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}$，并在 $b$ 味上产生其精确复共轭 $-\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}$；而在式 (S7) 中，吸引耦合 $U_2 \le 0$ 在双味上产生相同的实数耦合 $+\sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}$。

合并最近邻跃迁矩阵 $T_{ij} = \Delta\tau t$（$T = T^{\mathsf{T}} \in \mathbb{R}^{N\times N}$）与对角辅助场势矩阵 $V(\phi_\ell)$，其中对角矩阵元为

$$
V_{ii}(\phi_\ell) = -\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell} - \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}, \tag{S8}
$$

每个对称时间片通过 $e^{-\frac{1}{2}\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} e^{-\hat{\boldsymbol{a}}^\dagger V(\phi_\ell) \hat{\boldsymbol{a}}} e^{-\frac{1}{2}\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ 作用在 $a$ 味上，并通过复共轭势 $V^*(\phi_\ell)$ 作用在 $b$ 味上。因此，完整的 $N_\tau$ 切片单粒子演化矩阵精确满足 $\mathcal{B}_b(\tau_2,\tau_1) = \mathcal{B}_a(\tau_2,\tau_1)^*$。

---

## II. 定粒子数乘积试探态与矢量算法

在一般多玻色子体系中，计算任意 Fock 态之间的交叠需要求解矩阵积和式，其精确计算复杂度随粒子数呈指数增长 [107]。本节将逐步展示如何通过选取乘积试探凝聚态来彻底消除这一瓶颈，将所有构型交叠、等时观测量以及局域 Metropolis 更新完全归约到 $N$ 分量矢量运算。

### II.A. 归一化与双态交叠

设 $P = (P_1, \ldots, P_N)^{\mathsf{T}} \in \mathbb{C}^N$ 为单粒子轨道矢量，定义 $N_b$ 玻色子试探凝聚态

$$
|\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle,
    \qquad \hat{\boldsymbol{a}}^\dagger P \equiv \sum_{i=1}^N \hat a_i^\dagger P_i. \tag{S9}
$$

为计算两个一般凝聚态 $|\Phi_T^{(1)}(P_L)\rangle$ 与 $|\Phi_T^{(1)}(P_R)\rangle$ 之间的交叠，我们在格点基矢下展开两侧的 $N_b$ 重乘积：

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \frac{1}{N_b!} \sum_{i_1,\ldots,i_{N_b}=1}^N \sum_{j_1,\ldots,j_{N_b}=1}^N (P_L^*)_{i_1}\cdots (P_L^*)_{i_{N_b}} (P_R)_{j_1}\cdots (P_R)_{j_{N_b}}
      \langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle. \tag{S10}
$$

利用对易关系 $[\hat a_i, \hat a_j^\dagger] = \delta_{ij}$ 将全部 $N_b$ 个湮灭算符向右与产生算符收缩，等价于对对称群 $S_{N_b}$ 中的全部 $N_b!$ 个置换求和，从而给出 $\langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle = \sum_{\pi \in S_{N_b}} \prod_{m=1}^{N_b} \delta_{i_m, j_{\pi(m)}}$。由于每个置换均贡献完全相同的乘积 $\prod_{m=1}^{N_b} \sum_{i=1}^N (P_L^*)_i (P_R)_i = (P_L^\dagger P_R)^{N_b}$，对全部 $N_b!$ 项求和恰好与归一化因子 $1/N_b!$ 相消：

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \left(P_L^\dagger P_R\right)^{N_b}. \tag{S11}
$$

特别地，取 $P_L = P_R = P$ 即可看出，只要满足 $P^\dagger P = 1$，$|\Phi_T^{(1)}(P)\rangle$ 便具有单位模长。

### II.B. 单体高斯演化算符下的代数封闭性

接下来我们证明单体高斯演化算符可将任意单轨道凝聚态精确映射为另一个单轨道凝聚态。设对任意 $N\times N$ 复矩阵 $T$ 有 $\hat H_{\mathrm{1b}} = \hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}} = \sum_{jk} \hat a_j^\dagger T_{jk} \hat a_k$，并定义相似变换后的产生算符行矢量 $\hat{\boldsymbol{A}}(\lambda) \equiv e^{-\lambda \hat H_{\mathrm{1b}}} \hat{\boldsymbol{a}}^\dagger e^{\lambda \hat H_{\mathrm{1b}}}$。对参数 $\lambda$ 求导可得

$$
\frac{\mathrm{d}}{\mathrm{d}\lambda} \hat A_i(\lambda)
    = - e^{-\lambda \hat H_{\mathrm{1b}}} [\hat H_{\mathrm{1b}}, \hat a_i^\dagger] e^{\lambda \hat H_{\mathrm{1b}}}. \tag{S12}
$$

利用对易恒等式 $[\hat a_j^\dagger \hat a_k, \hat a_i^\dagger] = \hat a_j^\dagger \delta_{ki}$ 计算该对易子：

$$
[\hat H_{\mathrm{1b}}, \hat a_i^\dagger]
    = \sum_{j,k=1}^N T_{jk} \hat a_j^\dagger \delta_{ki}
    = \sum_{j=1}^N \hat a_j^\dagger T_{ji}
    = \left(\hat{\boldsymbol{a}}^\dagger T\right)_i. \tag{S13}
$$

因此 $\hat{\boldsymbol{A}}(\lambda)$ 满足线性微分方程 $\frac{\mathrm{d}}{\mathrm{d}\lambda} \hat{\boldsymbol{A}}(\lambda) = - \hat{\boldsymbol{A}}(\lambda) T$ 及初值条件 $\hat{\boldsymbol{A}}(0) = \hat{\boldsymbol{a}}^\dagger$。积分至 $\lambda = 1$ 得到 $\hat{\boldsymbol{A}}(1) = \hat{\boldsymbol{a}}^\dagger e^{-T}$，整理后即得算符跨过演化算符的拉出恒等式：

$$
e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger
    = \hat{\boldsymbol{a}}^\dagger e^{-T} e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}. \tag{S14}
$$

将 $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ 逐次推过全部 $N_b$ 个 $(\hat{\boldsymbol{a}}^\dagger P)$ 因子，并利用 Fock 真空的不变性 $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}|0\rangle = |0\rangle$，便完成了代数封闭性的严格证明：

$$
e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
    = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger e^{-T} P\right)^{N_b} |0\rangle
    = |\Phi_T^{(1)}(e^{-T} P)\rangle. \tag{S15}
$$

将式 (S15) 逐片迭代应用于虚时演化算符 $\hat U(\tau_2, \tau_1) = \prod_\ell e^{-\hat{\boldsymbol{a}}^\dagger h_\ell(\phi_\ell) \hat{\boldsymbol{a}}}$，即可把右矢与左矢分别映射为 $|\Phi_T^{(1)}(P_R(\tau))\rangle$ 与 $\langle \Phi_T^{(1)}(P_L(\tau))|$，其中

$$
P_R(\tau) = \mathcal{B}(\tau,0)P, \qquad
    P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau), \qquad
    \mathcal{B}(\tau_2,\tau_1) = \prod_\ell e^{-h_\ell(\phi_\ell)}. \tag{S16}
$$

将该演化分解式代入式 (S11)，即直接得到正文中的式 (1)：

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \langle \Phi_T^{(1)}(P_L(\tau)) | \Phi_T^{(1)}(P_R(\tau)) \rangle
    = \left[P_L^\dagger(\tau) P_R(\tau)\right]^{N_b}
    = \left[P^\dagger \mathcal{B}(2\theta,0) P\right]^{N_b}. \tag{S17}
$$

### II.C. 等时格林函数、$n$ 体关联函数与散粒噪声估计量

在虚时 $\tau$ 处给定辅助场构型 $\phi$ 时，等时正规序格林函数定义为 $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi = G_{ij}(\tau) - \delta_{ij}$，其中 $G_{ij}(\tau) = \langle \hat a_i \hat a_j^\dagger \rangle_\phi$。引入仅有一个非零矩阵元 $E^{(ji)}_{ji} = 1$ 的 $N\times N$ 源矩阵 $E^{(ji)}$（满足 $\hat{\boldsymbol{a}}^\dagger E^{(ji)} \hat{\boldsymbol{a}} = \hat a_j^\dagger \hat a_i$），通过对源参数 $\lambda$ 取对数微商即可求得 $\overline{G}_{ij}(\tau)$：

$$
\begin{aligned}
\overline{G}_{ij}(\tau)
    &= \left.\frac{\partial}{\partial \lambda} \ln \langle \Phi_T^{(1)} | \hat U(2\theta,\tau) e^{\lambda \hat a_j^\dagger \hat a_i} \hat U(\tau,0) | \Phi_T^{(1)} \rangle \right|_{\lambda=0} \\
&= \left.\frac{\partial}{\partial \lambda} \ln \left( \left[ P^\dagger \mathcal{B}(2\theta,\tau) e^{\lambda E^{(ji)}} \mathcal{B}(\tau,0) P \right]^{N_b} \right) \right|_{\lambda=0} \\
&= N_b \frac{P_L^\dagger(\tau) E^{(ji)} P_R(\tau)}{P_L^\dagger(\tau) P_R(\tau)}
    = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)},
\end{aligned} \tag{S18}
$$

由此精确重现了正文式 (2) 的秩 1 外积形式。

一般的正规序 $n$ 体期望值可直接由玻色子升降算符作用在 $|\Phi_T^{(1)}(P, N_b)\rangle$ 上的关系（此处显式写出粒子数）导出。利用 $[\hat a_j, (\hat{\boldsymbol{a}}^\dagger P)^{N_b}] = N_b P_j (\hat{\boldsymbol{a}}^\dagger P)^{N_b-1}$ 与 $\hat a_j |0\rangle = 0$，可得

$$
\hat a_j |\Phi_T^{(1)}(P, N_b)\rangle = \sqrt{N_b}\, P_j |\Phi_T^{(1)}(P, N_b-1)\rangle,
    \qquad
    \langle \Phi_T^{(1)}(P, N_b)| \hat a_i^\dagger = \langle \Phi_T^{(1)}(P, N_b-1)| P_i^* \sqrt{N_b}. \tag{S19}
$$

在左右两侧连续作用该关系 $n$ 次（$n \le N_b$），即得

$$
\begin{aligned}
\langle \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} \rangle_\phi
    &= \frac{\langle \Phi_T^{(1)}(P_L, N_b) | \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} | \Phi_T^{(1)}(P_R, N_b) \rangle}{\langle \Phi_T^{(1)}(P_L, N_b) | \Phi_T^{(1)}(P_R, N_b) \rangle} \\
&= N_b(N_b-1)\cdots(N_b-n+1)\, (P_L^\dagger)_{i_1}\cdots (P_L^\dagger)_{i_n} (P_R)_{j_n}\cdots (P_R)_{j_1} \frac{(P_L^\dagger P_R)^{N_b - n}}{(P_L^\dagger P_R)^{N_b}} \\
&= \frac{N_b(N_b-1)\cdots(N_b-n+1)}{N_b^n}\, \overline{G}_{j_1 i_1} \cdots \overline{G}_{j_n i_n}.
\end{aligned} \tag{S20}
$$

对于 $n = 2$ 的同味密度关联，将算符正规排序 $\hat n_{a,i} \hat n_{a,j} = \hat a_i^\dagger \hat a_j^\dagger \hat a_j \hat a_i + \delta_{ij} \hat a_i^\dagger \hat a_i$ 后给出

$$
\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi
    = \frac{N_b - 1}{N_b} \overline{G}_{ii} \overline{G}_{jj} + \delta_{ij} \overline{G}_{ii}, \tag{S21}
$$

而对于两个共轭味道，异味关联满足 $\langle \hat n_{a,i} \hat n_{b,j} \rangle_\phi = \langle \hat n_{a,i} \rangle_\phi \langle \hat n_{b,j} \rangle_\phi = \overline{G}_{ii} \overline{G}_{jj}^*$，配对超流关联则化简为 $\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle_\phi = \overline{G}_{ji} \overline{G}_{ji}^* = |\overline{G}_{ji}|^2$。

式 (S21) 同时也揭示了正文中两类局域化估计量的重要差异。将 $\langle \hat n_{a,i}^2 \rangle_\phi$ 对所有格点求和定义标准逆参与率 $\mathrm{IPR} \equiv N_b^{-2} \sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}$，其中包含线性的散粒噪声贡献 $N_b^{-2}\sum_i \overline{\langle \hat n_{a,i} \rangle_\phi} = 1/N_b$。在 $\langle \hat n_{a,i} \rangle \approx N_b/N$ 的均匀超流相中，$\mathrm{IPR} \approx 1/N_b + (N_b-1)/(N_b N) \approx 1/N_b + 1/N$，因此只要处于低填充区 $n \ll 1$，散粒噪声项便会占据主导地位。扣除这一在位玻色对易子项，便分离出构型平均场估计量

$$
\overline{\mathrm{IPR}} \equiv \frac{1}{N_b^2} \sum_{i=1}^{N} \operatorname{Re}\overline{\langle \hat n_{a,i} \rangle_\phi^2},
    \qquad
    \overline{\xi} = \overline{\mathrm{IPR}}^{-1/2}, \tag{S22}
$$

即便在极稀薄填充 $n = 1/18$ 下，该估计量也能在整个均匀相中清晰给出 $\overline{\xi} \approx \sqrt{N} = L$；而在稠密液滴（$N_b \gg 10^2$）中，$\mathrm{IPR}$ 与 $\overline{\mathrm{IPR}}$ 的偏差小于百分之一。

### II.D. 快速局域更新与矢量数值稳定化

当一次局域 Metropolis 试探更新仅改变格点 $i$、时间切片 $\tau$ 处的单个在位辅助场时，对角切片指数矩阵元变为 $e^{-h_i'} = (1 + \Delta_i)e^{-h_i}$，其中 $\Delta_i = e^{-(h_i'-h_i)}-1$。引入矩阵 $\Delta = \operatorname{diag}(0,\ldots,\Delta_i,\ldots,0)$，单粒子交叠随之更新为

$$
r_b \equiv \frac{P_L^\dagger(\tau) (I_N + \Delta) P_R(\tau)}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau), \tag{S23}
$$

这正是正文式 (2) 后的比值公式。计算 $r_b$ 仅需 $O(1)$ 次运算，对应的单味（或共轭双味）权重比即为 $r_b^{N_b}$（或 $|r_b|^{2N_b}$）。一旦接受更新，只需同步更新单个分量 $[P_R'(\tau)]_i = (1+\Delta_i)[P_R(\tau)]_i$ 与标量内积 $(P_L^\dagger P_R)' = P_L^\dagger P_R + \Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i$。将 $P_R$ 或 $P_L^\dagger$ 跨过每个时间切片推进在一般情形下需 $O(N^2)$ 次运算（对于稀疏最近邻跃迁仅为 $O(N)$），从而实现了无需矩阵求逆的 $O(N_\tau N^2)$ 整次扫描复杂度。

在虚时演化过程中，矢量范数 $\|P_R(\tau)\|_2$ 与 $\|P_L^\dagger(\tau)\|_2$ 会随 $\tau$ 呈指数增长或衰减。每隔 $N_{\mathrm{wrap}}$ 个切片（$N_{\mathrm{wrap}} = 5$–$10$）将 $P_R(\tau)$ 与 $P_L^\dagger(\tau)$ 分别替换为单位矢量 $\tilde P_R(\tau) = P_R(\tau)/\|P_R(\tau)\|_2$ 和 $\tilde P_L^\dagger(\tau) = P_L^\dagger(\tau)/\|P_L^\dagger(\tau)\|_2$，即可令所有数值始终保持有界，同时因为归一化因子在分子与分母之间严格相消，式 (S18) 与式 (S23) 的结果丝毫不受影响。此外，通过 $|r_b|^{2N_b} = \exp[2N_b \operatorname{Re}\ln(1 + \Delta_i \overline{G}_{ii}/N_b)]$ 计算权重比，并在 $|z| < 10^{-6}$ 时对 $\ln(1+z)$ 采用 Taylor 展开，即便对于 $N_b > 10^6$ 的大粒子数也能完全避免浮点溢出与有效数字抵消。

### II.E. 双味试探态

对于粒子数满足 $N_a = N_b$ 且演化矩阵满足 $\mathcal{B}_b = \mathcal{B}_a^*$ 的双味玻色子 $\hat{\boldsymbol{a}}$ 与 $\hat{\boldsymbol{b}}$，生产计算所采用的共轭乘积态即正文式 (3)：

$$
|\Phi_T^{(2)}(P)\rangle = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle, \tag{S24}
$$

其交叠满足 $|P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \ge 0$，并在单构型下恒满足 $\langle \hat a_i^\dagger \hat b_j \rangle_\phi = 0$ 与 $\langle \hat b_i^\dagger \hat b_j \rangle_\phi = \overline{G}_{ji}^*$。当哈密顿量中包含跨味跃迁项时，对称化的总粒子数凝聚态 $|\tilde\Phi_T(P)\rangle = [(2N_b)!]^{-1/2} (\hat{\boldsymbol{a}}^\dagger P + \hat{\boldsymbol{b}}^\dagger P^*)^{2N_b} |0\rangle$ 依然在单体演化下保持封闭，且允许单构型下出现非零的跨味格林函数；而在跨味项消失时，它则自然退化为 $[2\operatorname{Re}(P^\dagger \mathcal{B}_a P)]^{2N_b} \ge 0$。

---

## III. 时间反演对称性证明与玻色积和式

本节给出正文定理 1 在反幺正时间反演算符 $\Theta = U \mathcal{K}$（$U^\dagger U = I$，$\mathcal{K}$ 为复共轭）下针对单轨道凝聚态与一般双轨道玻色积和式的完整证明，并剖析满足 $\Theta^2 = -I$ 的反幺正对称性为何无法保护玻色子构型权重的非负性。由于 $\Theta^2 = U U^* = \pm I$ 且 $U^\dagger = U^{-1}$，右乘 $U^{\mathsf{T}}$ 立即可得：当 $\Theta^2 = +I$ 时有 $U^{\mathsf{T}} = U$，而当 $\Theta^2 = -I$ 时有 $U^{\mathsf{T}} = -U$。

### III.A. $\Theta^2 = +I$ 下的单轨道试探态

假设每一个 HS 解耦切片矩阵 $h_\ell(\phi_\ell)$ 均与 $\Theta = U\mathcal{K}$ 对易，即 $U h_\ell(\phi_\ell)^* U^\dagger = h_\ell(\phi_\ell)$，从而有 $U \mathcal{B}(2\theta,0)^* U^\dagger = \mathcal{B}(2\theta,0)$。对于在 $\Theta^2 = +I$（$U^{\mathsf{T}} = U$）下满足 $P = \Theta P = U P^*$ 的单轨道试探态 $|\Phi_T^{(1)}(P)\rangle$，我们有 $P^* = U^\dagger P$ 以及 $P^{\mathsf{T}} = (U P^*)^{\mathsf{T}} = P^\dagger U^{\mathsf{T}} = P^\dagger U$。对单粒子交叠取复共轭可得

$$
\left(P^\dagger \mathcal{B} P\right)^*
    = P^{\mathsf{T}} \mathcal{B}^* P^*
    = \left(P^\dagger U\right) \left(U^\dagger \mathcal{B} U\right) \left(U^\dagger P\right)
    = P^\dagger \mathcal{B} P \in \mathbb{R}. \tag{S25}
$$

将该严格实数标量乘以任意偶数玻色子数幂次 $N_b = 2m$（$m \in \mathbb{Z}_{\ge 1}$），即保证 $[P^\dagger \mathcal{B}(2\theta,0) P]^{2m} \ge 0$，从而证明了定理 1 的单轨道部分。在物理上，这一结论适用于偶数粒子数下的单味吸引 Bose-Hubbard 模型（$U_1 = 0$，$U_2 \le 0$）。

### III.B. $\Theta^2 = +I$ 下的双轨道玻色积和式

现在考虑具有产生算符 $\hat{\boldsymbol{\psi}}^\dagger$ 的一般 $N_{\mathrm{m}}$ 模式玻色体系，其单体演化算符 $\hat U(2\theta,0)$ 对应的 $N_{\mathrm{m}} \times N_{\mathrm{m}}$ 矩阵 $\mathcal{B} \equiv \mathcal{B}(2\theta,0)$ 与 $\Theta = U\mathcal{K}$ 对易（$U \mathcal{B}^* U^\dagger = \mathcal{B}$），从而允许任意保持 $\Theta$ 不变性的跨味或自旋轨道耦合。选取将任意归一化单粒子矢量 $P_1 \equiv P$（$P_1^\dagger P_1 = 1$）与其正交时间反演共轭态 $P_2 \equiv \Theta P = U P_1^*$（$P_1^\dagger P_2 = 0$）配对而成的双轨道试探态

$$
|\Phi_T^{(2)}(P_1, P_2)\rangle = \mathcal{N} \left(\hat{\boldsymbol{\psi}}^\dagger P_1\right)^{N_b} \left(\hat{\boldsymbol{\psi}}^\dagger P_2\right)^{N_b} |0\rangle, \tag{S26}
$$

其中 $\mathcal{N} > 0$ 为实归一化常数（当 $P_1^\dagger P_2 = 0$ 时 $\mathcal{N} = 1/N_b!$）。定义四个单粒子交叠标量：

$$
\alpha \equiv P_1^\dagger \mathcal{B} P_1, \qquad
    \tilde\alpha \equiv P_2^\dagger \mathcal{B} P_2, \qquad
    \beta \equiv P_1^\dagger \mathcal{B} P_2, \qquad
    \tilde\beta \equiv P_2^\dagger \mathcal{B} P_1. \tag{S27}
$$

代入 $P_2 = U P_1^*$ 与 $\mathcal{B}^* = U^\dagger \mathcal{B} U$ 可直接求得 $\tilde\alpha$：

$$
\tilde\alpha = (P_1^{\mathsf{T}} U^\dagger) \mathcal{B} (U P_1^*) = P_1^{\mathsf{T}} \mathcal{B}^* P_1^* = \left(P_1^\dagger \mathcal{B} P_1\right)^* = \alpha^*. \tag{S28}
$$

类似地，对 $\beta$ 取复共轭并在 $\Theta^2 = \pm I$ 下应用 $U U^* = \pm I$，即可建立 $\tilde\beta$ 与 $\beta^*$ 的关系：

$$
\beta^* = \left(P_1^\dagger \mathcal{B} U P_1^*\right)^*
    = P_1^{\mathsf{T}} \mathcal{B}^* U^* P_1
    = P_1^{\mathsf{T}} \left(U^\dagger \mathcal{B} U\right) U^* P_1
    = \pm P_1^{\mathsf{T}} U^\dagger \mathcal{B} P_1
    = \pm P_2^\dagger \mathcal{B} P_1
    = \pm \tilde\beta \qquad (\Theta^2 = \pm I). \tag{S29}
$$

为计算 $2N_b$ 玻色子交叠 $\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle$，引入演化后的产生算符 $\hat c_1^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_1)$、$\hat c_2^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_2)$ 以及湮灭算符 $\hat d_1 = P_1^\dagger \hat{\boldsymbol{\psi}}$、$\hat d_2 = P_2^\dagger \hat{\boldsymbol{\psi}}$。它们满足对易关系 $[\hat d_1, \hat c_1^\dagger] = \alpha$、$[\hat d_1, \hat c_2^\dagger] = \beta$、$[\hat d_2, \hat c_1^\dagger] = \tilde\beta$ 以及 $[\hat d_2, \hat c_2^\dagger] = \alpha^*$。将 $\langle 0 | \hat d_1^{N_b} \hat d_2^{N_b} (\hat c_1^\dagger)^{N_b} (\hat c_2^\dagger)^{N_b} | 0 \rangle$ 按全部 $(2N_b)!$ 项 Wick 收缩展开，恰为 $2N_b \times 2N_b$ 分块矩阵 $\left(\begin{smallmatrix} \alpha J & \beta J \\ \tilde\beta J & \alpha^* J \end{smallmatrix}\right)$ 的积和式，其中 $J$ 为 $N_b \times N_b$ 全 1 矩阵。按与 $\hat c_2^\dagger$ 配对的 $\hat d_1$ 算符个数 $k \in \{0, 1, \ldots, N_b\}$ 对所有收缩归类计数，可分为以下三步精确完成：

1. 从 $N_b$ 个 $\hat d_1$ 中选取 $k$ 个并与 $N_b$ 个 $\hat c_2^\dagger$ 中选出的 $k$ 个进行配对（共 $\binom{N_b}{k}^2$ 种选法），再对这 $k$ 组配对做全排列（$k!$ 种方式），给出因子 $\binom{N_b}{k}^2 k! \beta^k$。
2. 将剩余的 $N_b - k$ 个 $\hat d_1$ 与 $N_b$ 个 $\hat c_1^\dagger$ 中选出的 $N_b - k$ 个进行配对（目标 $\hat c_1^\dagger$ 有 $\binom{N_b}{N_b-k} = \binom{N_b}{k}$ 种选法，配对方式有 $(N_b-k)!$ 种排列），给出因子 $\binom{N_b}{k} (N_b - k)! \alpha^{N_b - k}$。
3. 将全部 $N_b$ 个 $\hat d_2$ 划分为两部分：其中 $k$ 个与剩余的 $k$ 个 $\hat c_1^\dagger$ 配对，其余 $N_b - k$ 个与剩余的 $N_b - k$ 个 $\hat c_2^\dagger$ 配对，贡献因子 $\binom{N_b}{k} k! (N_b - k)! \tilde\beta^k (\alpha^*)^{N_b - k}$。

将全部组合因子相乘得到 $\binom{N_b}{k}^4 [k!(N_b-k)!]^2 = (N_b!)^2 \binom{N_b}{k}^2$。再代入式 (S29)（即 $\Theta^2 = \pm I$ 对应 $\tilde\beta = \pm \beta^*$），便得到精确的积和式恒等式：

$$
\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle
    = \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 \left(\pm 1\right)^k |\alpha|^{2(N_b - k)} |\beta|^{2k}. \tag{S30}
$$

当 $\Theta^2 = +I$ 时，式 (S30) 中的每一求和项对所有 $N_b \ge 1$ 均严格非负，从而圆满完成了定理 1 的证明。

### III.C. 为何 $\Theta^2 = -I$ 在玻色子投影 QMC 中失效

与巨正则系综玻色迹 [96] 以及费米子 Kramers 行列式 [75, 80] 不同，满足 $\Theta^2 = -I$（$U^{\mathsf{T}} = -U$）的反幺正对称性基于以下两个代数原因无法在 BPQMC 中保障权重非负性：

1. *单轨道正交性：* 对任意矢量 $P \in \mathbb{C}^{N_{\mathrm{m}}}$ 与反对称矩阵 $U$（$U^{\mathsf{T}} = -U$），将标量 $P^\dagger (\Theta P)$ 转置可得

   $$
   P^\dagger (\Theta P) = \sum_{ij} P_i^* U_{ij} P_j^* = -\sum_{ij} P_j^* U_{ji} P_i^* = -P^\dagger (\Theta P) = 0, \tag{S31}
   $$

   因此不存在满足 $P = \Theta P$ 的非零矢量。

2. *符号不定的玻色积和式：* 在式 (S30) 中，$\Theta^2 = -I$ 会引入交错符号因子 $(-1)^k$。当 $N_b = 1$ 时，玻色积和式化简为 $|\alpha|^2 - |\beta|^2$，只要跨轨道演化满足 $|\beta| > |\alpha|$ 便严格为负；而与之对应的 $2\times 2$ 费米子 Kramers 行列式则恒等于 $|\alpha|^2 + |\beta|^2 \ge 0$。

---

## IV. 精确对角化基准检验与模拟观测量

为验证算法的正确性，我们在周期边界 $3\times 3$ 三角晶格团簇与 $2\times 2\times 3$ kagome 晶格团簇上，针对 $U_1 > 0$（$U_2 = 0$）与 $U_2 < 0$（$U_1 = 0$）两类通道将双味 BPQMC 与基于 QuSpin 实现的固定粒子数扇区精确对角化（ED）[141] 进行全面基准对比 [图 S1]。所有基准模拟均取 $t = 1$、Trotter 步长 $\Delta\tau = 0.01$ 与均匀试探轨道 $P_i = 1/\sqrt{N}$（$N_b = 2, 3, 4$）。对于 $U_1 > 0$（$U_2 = 0$），取投影长度 $2\theta = 128$（三角晶格）与 $2\theta = 256$（kagome 晶格，用以充分分辨小能隙的平带流形）即可彻底消除激发态混入；而对于 $U_2 < 0$（$U_1 = 0$），$2\theta = 128$ 即可实现完全的基态收敛。在所有粒子数扇区与相互作用通道下，BPQMC 均在统计误差范围内与 ED 高度一致（$\Delta\tau = 0.01$ 处的残余 Trotter 离散化偏差约为 $\sim 10^{-3}$）。

> **FIG. S1. BPQMC 的精确对角化基准检验。** 空心符号表示带标准误差棒的 BPQMC 均值，实线表示单味玻色子数 $N_b = 2, 3, 4$ 下的 QuSpin ED 曲线（$t = 1$，$\Delta\tau = 0.01$）。(a),(b) $U_2 = 0$ 时三角晶格 $3\times 3$ 团簇（$2\theta = 128$）的每原胞动能 $E_{\mathrm{kin}}/L^2$ 与超流结构因子 $S_{\mathrm{SF}}(\boldsymbol{K})$ 随 $U_1/t$ 的变化。(c),(d) Kagome $2\times 2\times 3$ 团簇的结果：每原胞双占据数 $\langle \hat N_{\mathrm{dbl}}\rangle/L^2$ 随 $U_1/t$ 的变化（$U_2 = 0$，$2\theta = 256$）以及 $E_{\mathrm{kin}}/L^2$ 随 $|U_2|/t$ 的变化（$U_1 = 0$，$2\theta = 128$）。

记对辅助场的蒙特卡洛平均为 $\overline{\langle \cdots \rangle_\phi}$，格点总粒子数算符为 $\hat n_i = \hat n_{a,i} + \hat n_{b,i}$，则正文图 1 至图 S3 中报告的各等时观测量显式定义为：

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

其中 $\delta\boldsymbol{k}$ 为偏离有序波矢 $\boldsymbol{k}$ 的最小倒格矢步长（三角晶格单粒子 SF 取 $\boldsymbol{k} = \boldsymbol{K}$，kagome 晶格 PSF 取 $\boldsymbol{k} = \boldsymbol{\Gamma}$）。壳层平均径向剖面 $C_{\mathrm{SF}}(r)$ 与 $C_{\mathrm{PSF}}(r)$ 对所有最小像距离为 $r = \|\boldsymbol{r}\|_2$ 的格点对取平均；同时 $\mathrm{IPR} = N_b^{-2}\sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}$ 定义了有效尺度 $\xi = \mathrm{IPR}^{-1/2}$ 与内部有效密度 $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$。

---

## V. 液滴 Bogoliubov 理论、Kagome 塌缩与扩展诊断

### V.A. 可压缩三角晶格液滴的 Bogoliubov 推导

在具有阻挫跃迁 $t > 0$ 的三角晶格上，单粒子色散关系 $\varepsilon_{\boldsymbol{k}} = t |1 + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_1} + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_2}|^2 - 3t$ 在布里渊区角点 $\pm\boldsymbol{K}$ 处取得二重简并极小值 $\varepsilon_{\min} = -3t$。在弱 $U_1$ 下的均匀超流相中，$\pm\boldsymbol{K}$ 凝聚体振幅之间的干涉产生一个与超流序参量成正比的微弱 $2\boldsymbol{K} = \boldsymbol{K}'$ 密度调制谐波，而长投影演化（$2\theta = 1024$）证实均匀超流相与强耦合液滴相之间直接相连，并不存在独立的中间超固体相区间。

在包含 $N_{\mathrm{tot}} = 2N_b$ 个玻色子、线度为 $\xi$（面积 $A \sim \xi^2$）、内部密度为 $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$ 的自束缚液滴内部，玻色子在 $\boldsymbol{K}$ 附近局域凝聚，而强相对密度排斥（$U_1 n_{\mathrm{eff}} \gg t$）使相对涨落模产生能隙。以相对于 $\boldsymbol{K}$ 的动量算符 $\hat a_{\boldsymbol{K}+\boldsymbol{q}}$ 与 $\hat b_{\boldsymbol{K}+\boldsymbol{q}}$ 构造对称与反对称线性组合 $\hat s_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} + \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ 与 $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} - \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$，两者在等凝聚占据 $n_a = n_b = n_{\mathrm{eff}}/2$ 附近的二次型阶上相互解耦。将液滴核心内的相互作用 $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ 对 $\hat d_{\boldsymbol{q}}, \hat d_{\boldsymbol{q}}^\dagger$（$\boldsymbol{q} \neq 0$）展开至二次型阶，得到

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \left[ \left(\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}}\right) \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} + U_1 n_{\mathrm{eff}} \left(\hat d_{\boldsymbol{q}}^\dagger \hat d_{-\boldsymbol{q}}^\dagger + \hat d_{\boldsymbol{q}} \hat d_{-\boldsymbol{q}}\right) + U_1 n_{\mathrm{eff}} \right], \tag{S36}
$$

其中 $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$，$E_{\mathrm{uncorr}} = \sum_{\boldsymbol{q} \neq 0} U_1 n_{\mathrm{eff}} \approx U_1 N_{\mathrm{tot}}$ 为无关联裸相互作用代价。将共轭动量对 $(\boldsymbol{q}, -\boldsymbol{q})$ 编组为 $2\times 2$ 分块，并施行玻色 Bogoliubov 变换 $\hat d_{\boldsymbol{q}} = u_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}} + v_{\boldsymbol{q}} \hat\gamma_{-\boldsymbol{q}}^\dagger$（满足 $u_{\boldsymbol{q}}^2 - v_{\boldsymbol{q}}^2 = 1$、$u_{\boldsymbol{q}}^2 + v_{\boldsymbol{q}}^2 = (\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}})/\omega_{\boldsymbol{q}}$ 与 $2u_{\boldsymbol{q}} v_{\boldsymbol{q}} = -2U_1 n_{\mathrm{eff}}/\omega_{\boldsymbol{q}}$），即可将 $\hat H_{\mathrm{Bog}}$ 对角化为色散为 $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$ 的准粒子激发：

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \omega_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}}^\dagger \hat\gamma_{\boldsymbol{q}} + E_{\mathrm{uncorr}} + \frac{1}{2}\sum_{\boldsymbol{q} \neq 0} \left(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right). \tag{S37}
$$

在强耦合液滴区 $U_1 n_{\mathrm{eff}} \gg t \ge \epsilon_{\boldsymbol{q}}$，按小量 $\epsilon_{\boldsymbol{q}}/(U_1 n_{\mathrm{eff}})$ 展开 $\omega_{\boldsymbol{q}}$ 可得

$$
\frac{1}{2}\left(\sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right)
    = -U_1 n_{\mathrm{eff}} + \sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}} - \frac{1}{2}\epsilon_{\boldsymbol{q}} + O\!\left(\frac{\epsilon_{\boldsymbol{q}}^{3/2}}{\sqrt{U_1 n_{\mathrm{eff}}}}\right). \tag{S38}
$$

对液滴内部容纳的 $A \sim \xi^2$ 个动量模式求和，首项恰好与 $E_{\mathrm{uncorr}} = U_1 N_{\mathrm{tot}}$ 严格相消，仅留下正的束缚零点涨落能：

$$
E_{\mathrm{fluct}}(\xi) \sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi^2 \sqrt{t U_1 \frac{N_{\mathrm{tot}}}{\xi^2}} = \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi. \tag{S39}
$$

将该线性束缚代价与凝聚体包络波函数的动能局域化代价 $E_{\mathrm{kin}}(\xi) \sim t N_{\mathrm{tot}}/\xi^2$ 相平衡，即令 $\frac{\mathrm{d}}{\mathrm{d}\xi}\left( c_2 t N_{\mathrm{tot}}/\xi^2 + c_1 \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi \right) = 0$，便导出正文式 (6) 的可压缩幂律标度关系：$\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$、$\mathrm{IPR} \sim N_{\mathrm{tot}}^{-1/3}$ 以及 $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}^{2/3}$。

> **FIG. S2. 三角晶格液滴标度律与塌缩的扩展诊断（$t=1$）。** (a) 液滴尺度 $\xi$ 随 $N_{\mathrm{tot}}$ 变化的晶格尺寸无关性，对比 $U_1=5, 10$ 下 $L=30$（空心符号）与 $L=60$（实心符号）的数据及 $N_{\mathrm{tot}}^{1/6}$ Bogoliubov 斜率（虚线）。(b) 跨越 $L \in \{18,\ldots,60\}$ 与 $U_1 \in \{5,10,50,100\}$ 的重标度内部有效密度 $n_{\mathrm{eff}}(U_1/t)^{-1/3}$ 随 $N_{\mathrm{tot}}$ 的变化，证实可压缩 $N_{\mathrm{tot}}^{2/3}$ 标度律（虚线）。(c) $n=2$ 时 $R_{\mathrm{SF}}(\boldsymbol{K})$ 的有限尺寸渡越行为（$2\theta=1024$，$L=12\text{--}42$）。(d) $U_2 = -10^{-3} U_1$（$L=18$）时液滴尺度 $\xi$ 随 $N_{\mathrm{tot}}$ 的演化，展示粒子数超过临界值后向单格点塌缩（Single-Site Collapse，$\xi \to 1$）的急剧压缩。

图 S2(a) 表明，在固定 $N_{\mathrm{tot}}$ 与 $U_1$ 下，$L=30$ 与 $L=60$（$\xi \ll L$）的液滴尺度 $\xi$ 完全重合，证实了这是一种不依赖于环境晶格尺寸的真正自束缚态；图 S2(b) 则跨越 $L \in \{18,\ldots,60\}$ 与 $U_1 \in \{5,10,50,100\}$ 全面验证了 $n_{\mathrm{eff}} \propto N_{\mathrm{tot}}^{2/3}$ 的可压缩标度行为。对收敛的液滴数据（$\xi < 0.45L$，$N_{\mathrm{tot}} \in [10^3, 10^5]$）执行拟合 $\ln\xi = c + \alpha\ln N_{\mathrm{tot}} - \beta\ln U_1$，在 $U_1 = 50$（$\Delta\tau = 0.001$）下得到 $\alpha = 0.169(2)$（$\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.338(5)}$），在 $U_1 = 5$ 下得到 $\alpha = 0.178(3)$，在 $U_1 = 10$ 下得到 $\alpha = 0.179(4)$，在 $U_1 = 100$ 下得到 $\alpha = 0.181(12)$；多 $U_1$ 联合拟合给出 $\alpha = 0.178(4)$、$\beta = 0.158(4)$，而 $L=21$（$\Delta\tau = 0.005$，$U_1 \ge 20$）拟合给出 $\alpha = 0.169(6)$、$\beta = 0.196(7)$，所有指数均紧密围绕解析预言的 $1/6$。

这一能量平衡同样阐明了均匀超流相（Uniform SF）与超流液滴相（Superfluid Droplet）之间的有限尺寸渡越机制。将 $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ 代回 $E_{\mathrm{kin}} + E_{\mathrm{fluct}}$，可得液滴相对于 $-3t N_{\mathrm{tot}}$ 的额外能量标度为 $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$；而在弱耦合均匀超流相（$U_1 n \ll t$）中裸相互作用代价为 $E_{\mathrm{SF}} \sim U_1 N_{\mathrm{tot}}$（在强耦合均匀极限 $U_1 n \gg t$ 下，只要 $\xi < L$，零点涨落代价便满足 $L^2 \sqrt{t U_1 n} = L \sqrt{t U_1 N_{\mathrm{tot}}} > E_{\mathrm{drop}}$）。比较 $E_{\mathrm{drop}}$ 与 $E_{\mathrm{SF}}$ 并施加自束缚条件 $\xi \ll L$，即可推知在有限尺寸 $L$ 晶格上，当 $U_1 / t \sim \max(N_{\mathrm{tot}}^{-1/2},\, N_{\mathrm{tot}}/L^6)$ 以上时液滴在能量上占优。在固定填充密度 $n = N_{\mathrm{tot}}/L^2$ 下，渡越尺度 $U_{1,c}(L) \propto L^{-1}$ 随体系尺寸增大而系统性下降，完美解释了图 S2(c)（$L = 12\text{--}42$）中 $R_{\mathrm{SF}}(\boldsymbol{K})$ 的向下移动；至于渐近极限 $L \to \infty$ 下是否仍保留有限临界值 $U_{1,c} > 0$ 抑或趋于零，则尚待进一步研究。进一步施加微弱吸引耦合 $U_2 = -10^{-3} U_1$ 后，一旦 $|U_2|N_{\mathrm{tot}}$ 超越动能标度，液滴便会被迅速压缩至单格点塌缩（$\xi \to 1$）[图 S2(d)]。

### V.B. Kagome 平带塌缩与扩展有限尺寸诊断

在 $t > 0$ 的 kagome 晶格上，对角化三子格跃迁矩阵给出两个位于严格无色散最低平带 $\varepsilon_{\min} = -2t$ 之上的色散能带 [114]。占据单个六边形周界六个格点、且振幅按 $\psi_m = (-1)^m / \sqrt{6}$（$m = 1,\ldots,6$）交替取号的归一化紧致局域本征态（CLS），使其向所有外部三角形格点的跃迁严格相消，从而满足 $\hat H_0 |\psi_{\mathrm{hex}}\rangle = -2t |\psi_{\mathrm{hex}}\rangle$，并具有 $\mathrm{IPR} = 1/6$ 与 $C_{\mathrm{NN}} = 1/6$。将全部 $N_{\mathrm{tot}}$ 个玻色子凝聚到单个六格点 CLS 中，既能把动能极小化至平带底，又把粒子集中到六个格点上以抑制相对密度涨落，从而在弱耦合 PSF 之上稳定出六角塌缩相。

> **FIG. S3. Kagome 晶格有限尺寸、有限 $N_b$ 与 $U_2$ 效应的扩展诊断（$t=1$）。** (a) 稀薄填充 $n = 1/18$ 下 $L=6\text{--}36$ 的 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 有限尺寸渡越行为。(b) $L=12$ 时不同 $U_1 \in \{1,10,100,1000\}$ 下最近邻密度关联 $C_{\mathrm{NN}}$ 随填充数 $n$ 的变化，展示小 $N_b$ 团簇峰（$C_{\mathrm{NN}} > 1/6$）随后在跨越近三个数量级的填充范围内稳定落入 $C_{\mathrm{NN}} = 1/6$ 六角 CLS 平台（虚线），并在高 $n$ 区进入采样刚性区。(c) $n=2$（$L=12$）时，随着吸引强度 $|U_2|/U_1$ 增大，PSF 相边界 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 向下移动。(d) $n=2$（$L=12$）沿 $U_1 = 0.1$ 截面追踪 $\mathrm{IPR}$ 与 $C_{\mathrm{NN}}$ 从六角塌缩相（$1/6$）向单格点塌缩相（$\mathrm{IPR} \to 1$，$C_{\mathrm{NN}} \to 0$）的转变。

图 S3 汇总了支撑正文图 2 与图 3 的扩展 kagome 诊断结果。即便在极稀薄填充 $n = 1/18$ 下 [图 S3(a)]，随系统尺寸 $L = 6\text{--}36$ 增大，$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 从 PSF 向六角塌缩相的转变依然清晰锐化。在 $L=12$ 下扫描填充数 $n$ [图 S3(b)] 可见，极小粒子数区（$N_b \lesssim 27\text{--}36$）会暂时倾向于更紧凑的少格点团簇（$C_{\mathrm{NN}} > 1/6$），随后在横跨近三个数量级的填充区间内精确锁定在 $C_{\mathrm{NN}} = 1/6$ 的 CLS 平台上；在 $n \ge 10^3, U_1 \ge 10$ 处的下降源自定步长局域更新下从均匀试探态出发的慢弛豫行为（自关联时间 $\tau_{\mathrm{int}} \sim 10^3\text{--}10^4$），而在中等相互作用 $U_1 \le 1$ 处，高达 $L=48$ 的有限尺寸扫描证实了高 $n$ 下真正稳定的 PSF 相 [图 2(e) 插图]。最后，开启吸引相互作用 $U_2 < 0$ 会使 PSF 相边界下移 [图 S3(c)]，并驱动六角塌缩相转变为单格点塌缩相（$\mathrm{IPR} \to 1$，$C_{\mathrm{NN}} \to 0$）[图 S3(d)]。
