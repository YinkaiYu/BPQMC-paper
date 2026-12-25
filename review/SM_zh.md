# 补充材料：无符号问题的玻色投影量子蒙特卡洛

*本文档为 [`SM.tex`](../SM.tex) 的 1 比 1 中文 KaTeX 审阅镜像，与 [`main_zh.md`](main_zh.md) 采用完全一致的规范记号。定稿修改落盘至 `SM.tex` 并通过 `scripts/sync-review.py` 同步校验。*

**作者：** 余荫铠（Yin-Kai Yu）、魏忠超（Zhong-Chao Wei）、李自翔（Zi-Xiang Li）

**基线：** 清洁基线（无 diff 高亮框）。

---

## 审阅目录

- I. Hubbard-Stratonovich 解耦与对称 Trotter 结构
  - I.A. 对称二阶 Trotter-Suzuki 分解
  - I.B. 高斯 Hubbard-Stratonovich 恒等式
- II. 固定粒子数乘积试探态与矢量算法
  - II.A. 归一化与双态交叠
  - II.B. 单体高斯演化下的代数封闭性
  - II.C. 等时格林函数、$n$ 体关联与散粒噪声估计算子
  - II.D. 快速局域更新与矢量稳定化
  - II.E. 双味试探态
- III. 时间反演对称性证明与玻色积和式
  - III.A. $\Theta^2 = +I$ 下的单轨道试探态
  - III.B. $\Theta^2 = +I$ 下的双轨道玻色积和式
  - III.C. $\Theta^2 = -I$ 在玻色投影蒙特卡洛中失效的代数原因
- IV. 精确对角化基准检验与模拟可观测量
- V. 液滴 Bogoliubov 理论、笼目坍缩机制与扩展诊断
  - V.A. 可压缩三角晶格超流液滴的 Bogoliubov 推导
  - V.B. 笼目平带坍缩与扩展有限尺寸诊断

---

## I. Hubbard-Stratonovich 解耦与对称 Trotter 结构

本补充材料以与正文完全一致的记号，给出逐步完整的数学推导、精确对角化基准验证以及扩展有限尺寸诊断。我们首先确立规范双味哈密顿量，验证二阶虚时离散化，并完成将两条相互作用通道解耦为单体算符的高斯 Hubbard-Stratonovich（HS）恒等式。

考虑定义在 $N$ 格点晶格上的双味玻色子 $\hat a_i$ 与 $\hat b_i$（三角晶格 $N = L^2$，笼目晶格 $N = 3L^2$），局域粒子数算符 $\hat n_{a,i} = \hat a_i^\dagger \hat a_i$ 与 $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$ 满足对易关系 $[\hat a_i, \hat a_j^\dagger] = [\hat b_i, \hat b_j^\dagger] = \delta_{ij}$ 和 $[\hat a_i, \hat b_j^\dagger] = 0$。在每味粒子数相等（$N_a = N_b$，总粒子数 $N_{\mathrm{tot}} = 2N_b$，总填充数 $n = N_{\mathrm{tot}}/N$）的固定粒子数扇区中，正文式 (4) 的哈密顿量分解为二次型跃迁项与格点相互作用项：

$$
\hat H = \hat H_0 + \hat H_{\mathrm{int}}, \qquad
    \hat H_0 = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right), \qquad
    \hat H_{\mathrm{int}} = U_1 \sum_{i=1}^{N} \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_{i=1}^{N} \left(\hat n_{a,i} + \hat n_{b,i}\right)^2, \tag{S1}
$$

其中 $t > 0$ 表示阻挫近邻跃迁，$U_1 \ge 0$ 为排斥相对密度耦合，$U_2 \le 0$ 为吸引总密度耦合。

### I.A. 对称二阶 Trotter-Suzuki 分解

为将试探态演化总虚时 $2\theta = N_\tau \Delta\tau$，我们将投影区间等分为 $N_\tau$ 个步长为 $\Delta\tau$ 的时间切片。利用 Baker-Campbell-Hausdorff 展开对称乘积 $e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0}$，可直接确认所有 $\Delta\tau^2$ 阶误差项完全抵消：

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

将 $N_\tau = 2\theta/\Delta\tau$ 个切片相乘，累积的全局离散化误差为 $N_\tau \Delta\tau^3 = O(\Delta\tau^2)$ 阶 [72, 105]：

$$
e^{-2\theta \hat H}
    = \prod_{\ell=1}^{N_\tau} \left( e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0} \right) + O(\Delta\tau^2). \tag{S3}
$$

由于全部格点粒子数算符 $\hat n_{a,i}$ 与 $\hat n_{b,i}$ 在不同格点及两味之间两两对易，相互作用切片精确因子化为局域格点乘积：

$$
e^{-\Delta\tau \hat H_{\mathrm{int}}}
    = \prod_{i=1}^{N} e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2}. \tag{S4}
$$

### I.B. 高斯 Hubbard-Stratonovich 恒等式

为将每条四次型相互作用通道解耦为单体势，我们引入实高斯辅助场 [66, 67]。固定粒子数投影的一个关键优势在于：任意构型权重均为单粒子矩阵元的有限次多项式，因此无论排斥通道（$U_1 \ge 0$）还是吸引通道（$U_2 \le 0$），在任意辅助场取值下都严格有限，完全不受巨正则求迹收敛边界的限制。由于 $\hat O_\gamma = \hat n_{a,i} \mp \hat n_{b,i}$ 具有整数本征值且与标量对易，对指数配方即可直接计算高斯积分：

$$
\int_{-\infty}^{\infty} \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\, e^{-\frac{1}{2}\phi^2 + \alpha_\gamma \phi \hat O_\gamma}
    = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2} \int_{-\infty}^{\infty} \frac{\mathrm{d}\phi}{\sqrt{2\pi}}\, e^{-\frac{1}{2}(\phi - \alpha_\gamma \hat O_\gamma)^2}
    = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2}, \tag{S5}
$$

由 $e^{-z^2/2}$ 的全纯解析性可知，围道平移 $\phi \to \phi + \alpha_\gamma \hat O_\gamma$ 对任意复系数 $\alpha_\gamma \in \mathbb{C}$ 严格成立。令 $\frac{1}{2}\alpha_\gamma^2 = -\Delta\tau g_\gamma$ 即得到式 (S1) 两条物理通道对应的实场解耦分支：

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

在式 (S6) 中，排斥相互作用 $U_1 \ge 0$ 在 $a$ 味上产生虚耦合 $+\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}$，在 $b$ 味上产生其严格复共轭 $-\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}$。在式 (S7) 中，吸引相互作用 $U_2 \le 0$ 在两味上产生共享实耦合 $+\sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}$。

记近邻跃迁矩阵为 $T_{ij} = \Delta\tau t$（$T = T^{\mathsf{T}} \in \mathbb{R}^{N\times N}$），对角辅助场势矩阵 $V(\phi_\ell)$ 的对角元为

$$
V_{ii}(\phi_\ell) = -\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell} - \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}, \tag{S8}
$$

则每个对称切片通过 $e^{-\frac{1}{2}\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} e^{-\hat{\boldsymbol{a}}^\dagger V(\phi_\ell) \hat{\boldsymbol{a}}} e^{-\frac{1}{2}\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ 作用在 $a$ 味上，并通过复共轭势 $V^*(\phi_\ell)$ 作用在 $b$ 味上。由此，完整 $N_\tau$ 切片的单粒子演化矩阵严格满足 $\mathcal{B}_b(\tau_2,\tau_1) = \mathcal{B}_a(\tau_2,\tau_1)^*$。

---

## II. 固定粒子数乘积试探态与矢量算法

在一般多玻色子体系中，计算任意 Fock 态之间的交叠涉及计算量随粒子数呈指数增长的矩阵积和式 [107]。本节逐步演示乘积试探凝聚态如何彻底消除该瓶颈，将所有构型交叠、等时可观测量与局域 Metropolis 更新全部约化为 $N$ 分量矢量运算。

### II.A. 归一化与双态交叠

设 $P = (P_1, \ldots, P_N)^{\mathsf{T}} \in \mathbb{C}^N$ 为单粒子轨道矢量，定义 $N_b$ 玻色子试探凝聚态

$$
|\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle,
    \qquad \hat{\boldsymbol{a}}^\dagger P \equiv \sum_{i=1}^N \hat a_i^\dagger P_i. \tag{S9}
$$

为求两个未归一化凝聚态 $|\Phi_T^{(1)}(P_L)\rangle$ 与 $|\Phi_T^{(1)}(P_R)\rangle$ 的交叠，将两边的 $N_b$ 重乘积在格点基下展开：

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \frac{1}{N_b!} \sum_{i_1,\ldots,i_{N_b}=1}^N \sum_{j_1,\ldots,j_{N_b}=1}^N (P_L^*)_{i_1}\cdots (P_L^*)_{i_{N_b}} (P_R)_{j_1}\cdots (P_R)_{j_{N_b}}
      \langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle. \tag{S10}
$$

利用对易关系 $[\hat a_i, \hat a_j^\dagger] = \delta_{ij}$ 将全部 $N_b$ 个湮灭算符向右与产生算符缩并，需遍历 $N_b$ 阶对称群 $S_{N_b}$ 的所有 $N_b!$ 个置换，即 $\langle 0 | \hat a_{i_1}\cdots\hat a_{i_{N_b}} \hat a_{j_1}^\dagger\cdots\hat a_{j_{N_b}}^\dagger |0\rangle = \sum_{\pi \in S_{N_b}} \prod_{m=1}^{N_b} \delta_{i_m, j_{\pi(m)}}$。由于每个置换均贡献完全相同的乘积 $\prod_{m=1}^{N_b} \sum_{i=1}^N (P_L^*)_i (P_R)_i = (P_L^\dagger P_R)^{N_b}$，对全部 $N_b!$ 项求和恰好与归一化因子 $1/N_b!$ 抵消：

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \left(P_L^\dagger P_R\right)^{N_b}. \tag{S11}
$$

特别地，令 $P_L = P_R = P$ 立即表明：只要 $P^\dagger P = 1$，试探态 $|\Phi_T^{(1)}(P)\rangle$ 即严格归一。

### II.B. 单体高斯演化下的代数封闭性

本投影算法最核心的代数简化在于：任意单体高斯演化都将单轨道凝聚态直接映为另一个单轨道凝聚态，从而将 $N_b$ 粒子 Fock 空间演化替换为 $N$ 维单粒子矢量乘法。为严格证明这一封闭性，对任意 $N\times N$ 复矩阵 $T$ 令 $\hat H_{\mathrm{1b}} = \hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}} = \sum_{jk} \hat a_j^\dagger T_{jk} \hat a_k$，并定义相似变换后的产生算符行矢量 $\hat{\boldsymbol{A}}(\lambda) \equiv e^{-\lambda \hat H_{\mathrm{1b}}} \hat{\boldsymbol{a}}^\dagger e^{\lambda \hat H_{\mathrm{1b}}}$。对参数 $\lambda$ 求导得

$$
\frac{\mathrm{d}}{\mathrm{d}\lambda} \hat A_i(\lambda)
    = - e^{-\lambda \hat H_{\mathrm{1b}}} [\hat H_{\mathrm{1b}}, \hat a_i^\dagger] e^{\lambda \hat H_{\mathrm{1b}}}. \tag{S12}
$$

代入对易关系 $[\hat a_j^\dagger \hat a_k, \hat a_i^\dagger] = \hat a_j^\dagger \delta_{ki}$ 给出显式对易子

$$
[\hat H_{\mathrm{1b}}, \hat a_i^\dagger]
    = \sum_{j,k=1}^N T_{jk} \hat a_j^\dagger \delta_{ki}
    = \sum_{j=1}^N \hat a_j^\dagger T_{ji}
    = \left(\hat{\boldsymbol{a}}^\dagger T\right)_i. \tag{S13}
$$

因此 $\hat{\boldsymbol{A}}(\lambda)$ 满足线性微分方程 $\frac{\mathrm{d}}{\mathrm{d}\lambda} \hat{\boldsymbol{A}}(\lambda) = - \hat{\boldsymbol{A}}(\lambda) T$ 与初值 $\hat{\boldsymbol{A}}(0) = \hat{\boldsymbol{a}}^\dagger$。积分至 $\lambda = 1$ 得 $\hat{\boldsymbol{A}}(1) = \hat{\boldsymbol{a}}^\dagger e^{-T}$，移项即得算符穿行恒等式

$$
e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger
    = \hat{\boldsymbol{a}}^\dagger e^{-T} e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}. \tag{S14}
$$

将 $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}$ 依次穿过全部 $N_b$ 个 $(\hat{\boldsymbol{a}}^\dagger P)$ 因子并利用真空不变性 $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}}|0\rangle = |0\rangle$，即证得代数封闭性：

$$
e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
    = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger e^{-T} P\right)^{N_b} |0\rangle
    = |\Phi_T^{(1)}(e^{-T} P)\rangle. \tag{S15}
$$

沿虚时演化算符 $\hat U(\tau_2, \tau_1) = \prod_\ell e^{-\hat{\boldsymbol{a}}^\dagger h_\ell(\phi_\ell) \hat{\boldsymbol{a}}}$ 逐切片迭代式 (S15)，可将右矢与左矢分别映为 $|\Phi_T^{(1)}(P_R(\tau))\rangle$ 与 $\langle \Phi_T^{(1)}(P_L(\tau))|$，其中

$$
P_R(\tau) = \mathcal{B}(\tau,0)P, \qquad
    P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau), \qquad
    \mathcal{B}(\tau_2,\tau_1) = \prod_\ell e^{-h_\ell(\phi_\ell)}. \tag{S16}
$$

将其代入式 (S11) 立即导出正文式 (1)：

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \langle \Phi_T^{(1)}(P_L(\tau)) | \Phi_T^{(1)}(P_R(\tau)) \rangle
    = \left[P_L^\dagger(\tau) P_R(\tau)\right]^{N_b}
    = \left[P^\dagger \mathcal{B}(2\theta,0) P\right]^{N_b}. \tag{S17}
$$

### II.C. 等时格林函数、$n$ 体关联与散粒噪声估计算子

在固定辅助场构型 $\phi$ 与虚时 $\tau$ 处，正规序等时格林函数定义为 $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi = G_{ij}(\tau) - \delta_{ij}$，其中 $G_{ij}(\tau) = \langle \hat a_i \hat a_j^\dagger \rangle_\phi$。引入仅在 $(j,i)$ 元取 $1$ 的 $N\times N$ 源矩阵 $E^{(ji)}$（使得 $\hat{\boldsymbol{a}}^\dagger E^{(ji)} \hat{\boldsymbol{a}} = \hat a_j^\dagger \hat a_i$），对源参数 $\lambda$ 取对数导数即可求得 $\overline{G}_{ij}(\tau)$：

$$
\begin{aligned}
\overline{G}_{ij}(\tau)
    &= \left.\frac{\partial}{\partial \lambda} \ln \langle \Phi_T^{(1)} | \hat U(2\theta,\tau) e^{\lambda \hat a_j^\dagger \hat a_i} \hat U(\tau,0) | \Phi_T^{(1)} \rangle \right|_{\lambda=0} \\
&= \left.\frac{\partial}{\partial \lambda} \ln \left( \left[ P^\dagger \mathcal{B}(2\theta,\tau) e^{\lambda E^{(ji)}} \mathcal{B}(\tau,0) P \right]^{N_b} \right) \right|_{\lambda=0} \\
&= N_b \frac{P_L^\dagger(\tau) E^{(ji)} P_R(\tau)}{P_L^\dagger(\tau) P_R(\tau)}
    = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)},
\end{aligned} \tag{S18}
$$

这直接显式证明了等时格林函数坍缩为前向与后向演化单粒子矢量的纯秩一外积。

一般正规序 $n$ 体期望值可直接由升降算符作用在 $|\Phi_T^{(1)}(P, N_b)\rangle$（显式标出粒子数）上得到。由 $[\hat a_j, (\hat{\boldsymbol{a}}^\dagger P)^{N_b}] = N_b P_j (\hat{\boldsymbol{a}}^\dagger P)^{N_b-1}$ 与 $\hat a_j |0\rangle = 0$ 得

$$
\hat a_j |\Phi_T^{(1)}(P, N_b)\rangle = \sqrt{N_b}\, P_j |\Phi_T^{(1)}(P, N_b-1)\rangle,
    \qquad
    \langle \Phi_T^{(1)}(P, N_b)| \hat a_i^\dagger = \langle \Phi_T^{(1)}(P, N_b-1)| P_i^* \sqrt{N_b}. \tag{S19}
$$

在左右两侧各连续作用 $n$ 次（$n \le N_b$）即得

$$
\begin{aligned}
\langle \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} \rangle_\phi
    &= \frac{\langle \Phi_T^{(1)}(P_L, N_b) | \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} | \Phi_T^{(1)}(P_R, N_b) \rangle}{\langle \Phi_T^{(1)}(P_L, N_b) | \Phi_T^{(1)}(P_R, N_b) \rangle} \\
&= N_b(N_b-1)\cdots(N_b-n+1)\, (P_L^\dagger)_{i_1}\cdots (P_L^\dagger)_{i_n} (P_R)_{j_n}\cdots (P_R)_{j_1} \frac{(P_L^\dagger P_R)^{N_b - n}}{(P_L^\dagger P_R)^{N_b}} \\
&= \frac{N_b(N_b-1)\cdots(N_b-n+1)}{N_b^n}\, \overline{G}_{j_1 i_1} \cdots \overline{G}_{j_n i_n}.
\end{aligned} \tag{S20}
$$

对 $n = 2$ 同味密度关联，利用正规序重排 $\hat n_{a,i} \hat n_{a,j} = \hat a_i^\dagger \hat a_j^\dagger \hat a_j \hat a_i + \delta_{ij} \hat a_i^\dagger \hat a_i$ 得到

$$
\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi
    = \frac{N_b - 1}{N_b} \overline{G}_{ii} \overline{G}_{jj} + \delta_{ij} \overline{G}_{ii}, \tag{S21}
$$

而对共轭双味体系，异味密度关联满足 $\langle \hat n_{a,i} \hat n_{b,j} \rangle_\phi = \langle \hat n_{a,i} \rangle_\phi \langle \hat n_{b,j} \rangle_\phi = \overline{G}_{ii} \overline{G}_{jj}^*$，配对超流关联则化为 $\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle_\phi = \overline{G}_{ji} \overline{G}_{ji}^* = |\overline{G}_{ji}|^2$。

式 (S21) 同时揭示了正文中两类局域化估计算子的重要差异。对全晶格求和 $\langle \hat n_{a,i}^2 \rangle_\phi$ 定义标准逆参与率 $\mathrm{IPR} \equiv N_b^{-2} \sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}$，其包含线性散粒噪声贡献 $N_b^{-2}\sum_i \overline{\langle \hat n_{a,i} \rangle_\phi} = 1/N_b$。在 $\langle \hat n_{a,i} \rangle \approx N_b/N$ 的均匀超流中，$\mathrm{IPR} \approx 1/N_b + (N_b-1)/(N_b N) \approx 1/N_b + 1/N$，因而在稀薄填充 $n \ll 1$ 时散粒噪声项占主导。扣除格点对易项可分离出构型平均场估计算子

$$
\overline{\mathrm{IPR}} \equiv \frac{1}{N_b^2} \sum_{i=1}^{N} \operatorname{Re}\overline{\langle \hat n_{a,i} \rangle_\phi^2},
    \qquad
    \overline{\xi} = \overline{\mathrm{IPR}}^{-1/2}, \tag{S22}
$$

它在低至 $n = 1/18$ 的均匀相内依然干净地给出 $\overline{\xi} \approx \sqrt{N} = L$，而在高密度液滴内（$N_b \gg 10^2$）$\mathrm{IPR}$ 与 $\overline{\mathrm{IPR}}$ 吻合至百分之一以内。

### II.D. 快速局域更新与矢量稳定化

由于构型交叠仅依赖于内积 $P_L^\dagger(\tau) P_R(\tau)$，提议单格点辅助场更新完全无需矩阵求逆。当 Metropolis 提议改变格点 $i$ 与切片 $\tau$ 处的局域辅助场时，对角切片指数变为 $e^{-h_i'} = (1 + \Delta_i)e^{-h_i}$，其中 $\Delta_i = e^{-(h_i'-h_i)}-1$。引入 $\Delta = \operatorname{diag}(0,\ldots,\Delta_i,\ldots,0)$，单粒子交叠比直接由式 (S18) 的对角元给出：

$$
r_b \equiv \frac{P_L^\dagger(\tau) (I_N + \Delta) P_R(\tau)}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau). \tag{S23}
$$

计算 $r_b$ 仅需 $O(1)$ 标量算术，单味（或共轭双味）构型权重比分别为 $r_b^{N_b}$（或 $|r_b|^{2N_b}$）。接受更新时，只需修改单个分量 $[P_R'(\tau)]_i = (1+\Delta_i)[P_R(\tau)]_i$ 与标量交叠 $(P_L^\dagger P_R)' = P_L^\dagger P_R + \Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i$。沿每一时间切片推进 $P_R$ 或 $P_L^\dagger$ 一般需要 $O(N^2)$ 运算（近邻稀疏跃迁时为 $O(N)$），从而在不做任何矩阵求逆的情况下实现 $O(N_\tau N^2)$ 整扫复杂度。

在虚时演化过程中，矢量模长 $\|P_R(\tau)\|_2$ 与 $\|P_L^\dagger(\tau)\|_2$ 会随 $\tau$ 指数增长或衰减。每隔 $N_{\mathrm{wrap}}$ 个切片（$N_{\mathrm{wrap}} = 5$–$10$）将 $P_R(\tau)$ 和 $P_L^\dagger(\tau)$ 替换为单位矢量 $\tilde P_R(\tau) = P_R(\tau)/\|P_R(\tau)\|_2$ 与 $\tilde P_L^\dagger(\tau) = P_L^\dagger(\tau)/\|P_L^\dagger(\tau)\|_2$，可使全部数值保持有界且不改变式 (S18) 与式 (S23)，因为模长因子在分子与分母之间严格相消。此外，通过 $|r_b|^{2N_b} = \exp[2N_b \operatorname{Re}\ln(1 + \Delta_i \overline{G}_{ii}/N_b)]$ 并在 $|z| < 10^{-6}$ 时对 $\ln(1+z)$ 采用泰勒展开，即使在 $N_b > 10^6$ 时也能彻底避免浮点溢出与有效数字相消。

### II.E. 双味试探态

对于满足 $N_a = N_b$ 且 $\mathcal{B}_b = \mathcal{B}_a^*$ 的双味玻色体系 $\hat{\boldsymbol{a}}$ 与 $\hat{\boldsymbol{b}}$，正文式 (2) 的共轭乘积态

$$
|\Phi_T^{(2)}(P)\rangle = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle, \tag{S24}
$$

具有非负交叠 $|P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \ge 0$，在每个构型下严格满足 $\langle \hat a_i^\dagger \hat b_j \rangle_\phi = 0$ 与 $\langle \hat b_i^\dagger \hat b_j \rangle_\phi = \overline{G}_{ji}^*$。当哈密顿量存在跨味跃迁时，对称化总粒子数凝聚态 $|\tilde\Phi_T(P)\rangle = [(2N_b)!]^{-1/2} (\hat{\boldsymbol{a}}^\dagger P + \hat{\boldsymbol{b}}^\dagger P^*)^{2N_b} |0\rangle$ 同样在单体演化下保持封闭，允许非零单构型跨味格林函数，且在跨味项为零时退化为 $[2\operatorname{Re}(P^\dagger \mathcal{B}_a P)]^{2N_b} \ge 0$。

---

## III. 时间反演对称性证明与玻色积和式

本节给出反幺正时间反演算符 $\Theta = U \mathcal{K}$（$U^\dagger U = I$，$\mathcal{K}$ 为复共轭）下定理 1 对单轨道凝聚态与一般双轨道玻色积和式的完整证明，并证明为何满足 $\Theta^2 = -I$ 的反幺正对称性无法保护玻色投影蒙特卡洛的权重正性。由 $\Theta^2 = U U^* = \pm I$ 及 $U^\dagger = U^{-1}$，两边乘以 $U^{\mathsf{T}}$ 立得：当 $\Theta^2 = +I$ 时 $U^{\mathsf{T}} = U$，当 $\Theta^2 = -I$ 时 $U^{\mathsf{T}} = -U$。

### III.A. $\Theta^2 = +I$ 下的单轨道试探态

设每个 HS 解耦后的切片矩阵 $h_\ell(\phi_\ell)$ 均与 $\Theta = U\mathcal{K}$ 对易，即 $U h_\ell(\phi_\ell)^* U^\dagger = h_\ell(\phi_\ell)$，从而 $U \mathcal{B}(2\theta,0)^* U^\dagger = \mathcal{B}(2\theta,0)$。对于 $\Theta^2 = +I$（$U^{\mathsf{T}} = U$）下满足 $P = \Theta P = U P^*$ 的单轨道试探态 $|\Phi_T^{(1)}(P)\rangle$，有 $P^* = U^\dagger P$ 与 $P^{\mathsf{T}} = (U P^*)^{\mathsf{T}} = P^\dagger U^{\mathsf{T}} = P^\dagger U$。对单粒子交叠取复共轭得

$$
\left(P^\dagger \mathcal{B} P\right)^*
    = P^{\mathsf{T}} \mathcal{B}^* P^*
    = \left(P^\dagger U\right) \left(U^\dagger \mathcal{B} U\right) \left(U^\dagger P\right)
    = P^\dagger \mathcal{B} P \in \mathbb{R}. \tag{S25}
$$

将该严格实数标量取任意偶数次幂 $N_b = 2m$（$m \in \mathbb{Z}_{\ge 1}$）即确保 $[P^\dagger \mathcal{B}(2\theta,0) P]^{2m} \ge 0$，证毕定理 1 的单轨道部分。物理上，这直接适用于偶数粒子数下的单味吸引玻色-哈伯德模型（$U_1 = 0$，$U_2 \le 0$）。

### III.B. $\Theta^2 = +I$ 下的双轨道玻色积和式

现考虑产生算符为 $\hat{\boldsymbol{\psi}}^\dagger$ 的一般 $N_{\mathrm{m}}$ 模式玻色体系，其单体演化算符 $\hat U(2\theta,0)$ 的 $N_{\mathrm{m}} \times N_{\mathrm{m}}$ 矩阵 $\mathcal{B} \equiv \mathcal{B}(2\theta,0)$ 与 $\Theta = U\mathcal{K}$ 对易（$U \mathcal{B}^* U^\dagger = \mathcal{B}$），允许任意保持 $\Theta$ 不变的跨味或自旋轨道耦合。取任意归一化单粒子矢量 $P_1 \equiv P$（$P_1^\dagger P_1 = 1$）及其时间反演伙伴 $P_2 \equiv \Theta P = U P_1^*$ 构造双轨道试探态

$$
|\Phi_T^{(2)}(P_1, P_2)\rangle = \mathcal{N} \left(\hat{\boldsymbol{\psi}}^\dagger P_1\right)^{N_b} \left(\hat{\boldsymbol{\psi}}^\dagger P_2\right)^{N_b} |0\rangle, \tag{S26}
$$

其中 $\mathcal{N} > 0$ 为实归一化常数（当 $P_1^\dagger P_2 = 0$ 时化为 $\mathcal{N} = 1/N_b!$）。定义四个单粒子交叠标量

$$
\alpha \equiv P_1^\dagger \mathcal{B} P_1, \qquad
    \tilde\alpha \equiv P_2^\dagger \mathcal{B} P_2, \qquad
    \beta \equiv P_1^\dagger \mathcal{B} P_2, \qquad
    \tilde\beta \equiv P_2^\dagger \mathcal{B} P_1. \tag{S27}
$$

代入 $P_2 = U P_1^*$ 与 $\mathcal{B}^* = U^\dagger \mathcal{B} U$ 直接求得 $\tilde\alpha$：

$$
\tilde\alpha = (P_1^{\mathsf{T}} U^\dagger) \mathcal{B} (U P_1^*) = P_1^{\mathsf{T}} \mathcal{B}^* P_1^* = \left(P_1^\dagger \mathcal{B} P_1\right)^* = \alpha^*. \tag{S28}
$$

同理，对 $\beta$ 取复共轭并代入 $\Theta^2 = \pm I$ 对应的 $U U^* = \pm I$，即得 $\tilde\beta$ 与 $\beta^*$ 的关系：

$$
\beta^* = \left(P_1^\dagger \mathcal{B} U P_1^*\right)^*
    = P_1^{\mathsf{T}} \mathcal{B}^* U^* P_1
    = P_1^{\mathsf{T}} \left(U^\dagger \mathcal{B} U\right) U^* P_1
    = \pm P_1^{\mathsf{T}} U^\dagger \mathcal{B} P_1
    = \pm P_2^\dagger \mathcal{B} P_1
    = \pm \tilde\beta \qquad (\Theta^2 = \pm I). \tag{S29}
$$

为计算 $2N_b$ 玻色子交叠 $\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle$，引入演化后的产生算符 $\hat c_1^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_1)$、$\hat c_2^\dagger = \hat{\boldsymbol{\psi}}^\dagger (\mathcal{B} P_2)$ 以及湮灭算符 $\hat d_1 = P_1^\dagger \hat{\boldsymbol{\psi}}$、$\hat d_2 = P_2^\dagger \hat{\boldsymbol{\psi}}$。其正则对易子为 $[\hat d_1, \hat c_1^\dagger] = \alpha$、$[\hat d_1, \hat c_2^\dagger] = \beta$、$[\hat d_2, \hat c_1^\dagger] = \tilde\beta$ 与 $[\hat d_2, \hat c_2^\dagger] = \alpha^*$。将 $\langle 0 | \hat d_1^{N_b} \hat d_2^{N_b} (\hat c_1^\dagger)^{N_b} (\hat c_2^\dagger)^{N_b} | 0 \rangle$ 按全部 $(2N_b)!$ 个 Wick 缩并展开，即得 $2N_b \times 2N_b$ 分块矩阵 $\left(\begin{smallmatrix} \alpha J & \beta J \\ \tilde\beta J & \alpha^* J \end{smallmatrix}\right)$ 的积和式（其中 $J$ 为 $N_b \times N_b$ 全 $1$ 矩阵）。按与 $\hat c_2^\dagger$ 配对的 $\hat d_1$ 算符个数 $k \in \{0, 1, \ldots, N_b\}$ 分类计数分为精确三步：

1. 从 $N_b$ 个 $\hat d_1$ 与 $N_b$ 个 $\hat c_2^\dagger$ 中各选出 $k$ 个进行配对（共 $\binom{N_b}{k}^2$ 种选法），并对这 $k$ 对作全排列（$k!$ 种方式），贡献因子 $\binom{N_b}{k}^2 k! \beta^k$。
2. 将剩余的 $N_b - k$ 个 $\hat d_1$ 与 $N_b$ 个 $\hat c_1^\dagger$ 中任选的 $N_b - k$ 个配对（目标选法 $\binom{N_b}{N_b-k} = \binom{N_b}{k}$ 种，排列方式 $(N_b-k)!$ 种），贡献因子 $\binom{N_b}{k} (N_b - k)! \alpha^{N_b - k}$。
3. 将 $N_b$ 个 $\hat d_2$ 划分为 $k$ 个与剩余 $k$ 个 $\hat c_1^\dagger$ 配对，以及 $N_b - k$ 个与剩余 $N_b - k$ 个 $\hat c_2^\dagger$ 配对，贡献因子 $\binom{N_b}{k} k! (N_b - k)! \tilde\beta^k (\alpha^*)^{N_b - k}$。

三步组合因子相乘得 $\binom{N_b}{k}^4 [k!(N_b-k)!]^2 = (N_b!)^2 \binom{N_b}{k}^2$。代入式 (S29)（$\Theta^2 = \pm I$ 对应 $\tilde\beta = \pm \beta^*$）即得精确积和式恒等式：

$$
\langle \Phi_T^{(2)}(P_1, P_2) | \hat U(2\theta,0) | \Phi_T^{(2)}(P_1, P_2) \rangle
    = \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 \left(\pm 1\right)^k |\alpha|^{2(N_b - k)} |\beta|^{2k}. \tag{S30}
$$

当 $\Theta^2 = +I$ 时，式 (S30) 中每一项对所有 $N_b \ge 1$ 均严格非负，定理 1 证毕。

### III.C. $\Theta^2 = -I$ 在玻色投影蒙特卡洛中失效的代数原因

与巨正则玻色求迹 [96] 及费米 Kramers 行列式 [75, 80] 不同，满足 $\Theta^2 = -I$（$U^{\mathsf{T}} = -U$）的反幺正对称性因两条代数原因无法保证 BPQMC 的权重正性：

1. *单轨道正交性：* 对任意矢量 $P \in \mathbb{C}^{N_{\mathrm{m}}}$ 与反对称矩阵 $U$（$U^{\mathsf{T}} = -U$），对标量 $P^\dagger (\Theta P)$ 取转置得

   $$
   P^\dagger (\Theta P) = \sum_{ij} P_i^* U_{ij} P_j^* = -\sum_{ij} P_j^* U_{ji} P_i^* = -P^\dagger (\Theta P) = 0, \tag{S31}
   $$

   因而不存在任何非零矢量满足 $P = \Theta P$。

2. *玻色积和式不定号：* 在式 (S30) 中，$\Theta^2 = -I$ 引入交替符号因子 $(-1)^k$。当 $N_b = 1$ 时，玻色积和式化为 $|\alpha|^2 - |\beta|^2$，只要跨轨道演化满足 $|\beta| > |\alpha|$ 便严格为负；与之对照，对应的 $2\times 2$ 费米 Kramers 行列式为 $|\alpha|^2 + |\beta|^2 \ge 0$。

综合上述结果，不同量子统计与系综之间呈现出鲜明的结构分野：费米辅助场行列式依赖 $\Theta^2 = -I$ 的 Kramers 简并 [75, 80, 82]，有限温巨正则玻色求迹在求迹收敛条件下对 $\Theta^2 = \pm I$ 均受保护 [96]，而固定粒子数玻色投影积和式则专需 $\Theta^2 = +I$ 以确保跨轨道缩并相长叠加。

---

## IV. 精确对角化基准检验与模拟可观测量

为验证算法精度，我们在周期边界条件的 $3\times 3$ 三角晶格与 $2\times 2\times 3$ 笼目晶格团簇上，跨 $U_1 > 0$（$U_2 = 0$）与 $U_2 < 0$（$U_1 = 0$）两条通道将双味 BPQMC 与基于 QuSpin [141] 实现的固定粒子数精确对角化（ED）逐点比对 [图 S1]。所有模拟均取 $t = 1$、Trotter 步长 $\Delta\tau = 0.01$ 及均匀试探轨道 $P_i = 1/\sqrt{N}$（$N_b = 2, 3, 4$）。在 $U_1 > 0$（$U_2 = 0$）时，投影长度取 $2\theta = 128$（三角晶格）与 $2\theta = 256$（笼目晶格，用以分辨小能隙平带流形）以消除激发态混入；在 $U_2 < 0$（$U_1 = 0$）时，$2\theta = 128$ 即可实现充分基态收敛。在所有粒子数扇区与相互作用通道下，BPQMC 结果均与 ED 在统计误差内精确吻合（$\Delta\tau = 0.01$ 处的残余 Trotter 离散化偏差约为 $10^{-3}$）。

> **FIG. S1. BPQMC 的精确对角化验证。** 空心符号的 BPQMC 均值及标准误差棒与实线所示的 QuSpin ED 曲线在每味粒子数 $N_b = 2, 3, 4$（$t = 1$，$\Delta\tau = 0.01$）下精确重合。(a),(b) $U_2 = 0$ 时 $3\times 3$ 三角晶格团簇（$2\theta = 128$）：单胞动能 $E_{\mathrm{kin}}/L^2$ 与超流结构因子 $S_{\mathrm{SF}}(\boldsymbol{K})$ 随 $U_1/t$ 的变化。(c),(d) $2\times 2\times 3$ 笼目团簇：$U_2 = 0$（$2\theta = 256$）时的单胞双占据数 $\langle \hat N_{\mathrm{dbl}}\rangle/L^2$ 随 $U_1/t$ 的变化，以及 $U_1 = 0$（$2\theta = 128$）时 $E_{\mathrm{kin}}/L^2$ 随 $|U_2|/t$ 的变化。

记辅助场蒙特卡洛平均为 $\overline{\langle \cdots \rangle_\phi}$，格点总粒子数算符为 $\hat n_i = \hat n_{a,i} + \hat n_{b,i}$，则正文图 1 至补充材料图 S3 所报告的等时可观测量显式定义为：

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

其中 $\delta\boldsymbol{k}$ 是距有序波矢 $\boldsymbol{k}$ 的最小倒格矢步长（三角晶格单体超流取 $\boldsymbol{k} = \boldsymbol{K}$，笼目配对超流取 $\boldsymbol{k} = \boldsymbol{\Gamma}$）。壳层平均径向剖面 $C_{\mathrm{SF}}(r)$ 与 $C_{\mathrm{PSF}}(r)$ 对所有最小像距离为 $r = \|\boldsymbol{r}\|_2$ 的格点对取平均，$\mathrm{IPR} = N_b^{-2}\sum_i \overline{\langle \hat n_{a,i}^2 \rangle_\phi}$ 由此定义 $\xi = \mathrm{IPR}^{-1/2}$ 与 $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$。

---

## V. 液滴 Bogoliubov 理论、笼目坍缩机制与扩展诊断

### V.A. 可压缩三角晶格超流液滴的 Bogoliubov 推导

在阻挫跃迁 $t > 0$ 的三角晶格上，单粒子色散 $\varepsilon_{\boldsymbol{k}} = t |1 + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_1} + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_2}|^2 - 3t$ 在布里渊区角点 $\pm\boldsymbol{K}$ 处取得简并极小值 $\varepsilon_{\min} = -3t$。在弱 $U_1$ 的均匀超流相中，$\pm\boldsymbol{K}$ 凝聚振幅之间的干涉会产生与超流序成正比的微弱 $2\boldsymbol{K} = \boldsymbol{K}'$ 密度谐波，而长虚时投影（$2\theta = 1024$）证实均匀超流与强耦合液滴相之间并不存在独立的超固相区。

在线性直径为 $\xi$（面积 $A \sim \xi^2$）、容纳 $N_{\mathrm{tot}} = 2N_b$ 个玻色子且内部密度为 $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$ 的自束缚液滴内部，玻色子在 $\boldsymbol{K}$ 点附近局域凝聚，强相对密度排斥（$U_1 n_{\mathrm{eff}} \gg t$）为相对涨落打开能隙。以 $\boldsymbol{K}$ 为原点引入动量算符 $\hat a_{\boldsymbol{K}+\boldsymbol{q}}$ 与 $\hat b_{\boldsymbol{K}+\boldsymbol{q}}$，对称组合 $\hat s_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} + \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ 与反对称组合 $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} - \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ 在等凝聚占据 $n_a = n_b = n_{\mathrm{eff}}/2$ 附近于二次型阶退耦。将液滴核心内的 $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ 展开至 $\hat d_{\boldsymbol{q}}, \hat d_{\boldsymbol{q}}^\dagger$（$\boldsymbol{q} \neq 0$）的二次项得

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \left[ \left(\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}}\right) \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} + U_1 n_{\mathrm{eff}} \left(\hat d_{\boldsymbol{q}}^\dagger \hat d_{-\boldsymbol{q}}^\dagger + \hat d_{\boldsymbol{q}} \hat d_{-\boldsymbol{q}}\right) + U_1 n_{\mathrm{eff}} \right], \tag{S36}
$$

其中 $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$，$E_{\mathrm{uncorr}} = \sum_{\boldsymbol{q} \neq 0} U_1 n_{\mathrm{eff}} \approx U_1 N_{\mathrm{tot}}$ 为无关联裸相互作用能。将共轭动量对 $(\boldsymbol{q}, -\boldsymbol{q})$ 组成 $2\times 2$ 分块并作玻色 Bogoliubov 旋转 $\hat d_{\boldsymbol{q}} = u_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}} + v_{\boldsymbol{q}} \hat\gamma_{-\boldsymbol{q}}^\dagger$（满足 $u_{\boldsymbol{q}}^2 - v_{\boldsymbol{q}}^2 = 1$、$u_{\boldsymbol{q}}^2 + v_{\boldsymbol{q}}^2 = (\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}})/\omega_{\boldsymbol{q}}$ 以及 $2u_{\boldsymbol{q}} v_{\boldsymbol{q}} = -2U_1 n_{\mathrm{eff}}/\omega_{\boldsymbol{q}}$），即可将 $\hat H_{\mathrm{Bog}}$ 对角化为色散为 $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$ 的准粒子：

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \omega_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}}^\dagger \hat\gamma_{\boldsymbol{q}} + E_{\mathrm{uncorr}} + \frac{1}{2}\sum_{\boldsymbol{q} \neq 0} \left(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right). \tag{S37}
$$

在强耦合液滴区 $U_1 n_{\mathrm{eff}} \gg t \ge \epsilon_{\boldsymbol{q}}$ 内，对小参数 $\epsilon_{\boldsymbol{q}}/(U_1 n_{\mathrm{eff}})$ 展开 $\omega_{\boldsymbol{q}}$ 得

$$
\frac{1}{2}\left(\sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right)
    = -U_1 n_{\mathrm{eff}} + \sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}} - \frac{1}{2}\epsilon_{\boldsymbol{q}} + O\!\left(\frac{\epsilon_{\boldsymbol{q}}^{3/2}}{\sqrt{U_1 n_{\mathrm{eff}}}}\right). \tag{S38}
$$

对液滴所支撑的 $A \sim \xi^2$ 个模式求和恰好完全抵消裸能量 $E_{\mathrm{uncorr}} = U_1 N_{\mathrm{tot}}$，仅留正的束缚零点涨落能

$$
E_{\mathrm{fluct}}(\xi) \sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi^2 \sqrt{t U_1 \frac{N_{\mathrm{tot}}}{\xi^2}} = \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi. \tag{S39}
$$

将该线性束缚代价与凝聚包络的动能局域化能 $E_{\mathrm{kin}}(\xi) \sim t N_{\mathrm{tot}}/\xi^2$ 相平衡，即令 $\frac{\mathrm{d}}{\mathrm{d}\xi}\left( c_2 t N_{\mathrm{tot}}/\xi^2 + c_1 \sqrt{t U_1 N_{\mathrm{tot}}}\,\xi \right) = 0$，立得正文式 (5) 的可压缩幂律标度：

$$
\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
    \mathrm{IPR} = \xi^{-2} \sim \left(\frac{U_1}{t}\right)^{1/3} N_{\mathrm{tot}}^{-1/3}, \qquad
    n_{\mathrm{eff}} = \frac{N_{\mathrm{tot}}}{\xi^2} \sim \left(\frac{U_1}{t}\right)^{1/3} N_{\mathrm{tot}}^{2/3}. \tag{S40}
$$

> **FIG. S2. 三角晶格扩展液滴标度与坍缩诊断（$t=1$）。** (a) 液滴尺度 $\xi$ 随 $N_{\mathrm{tot}}$ 变化的晶格尺寸无关性，对比 $L=30$（空心符号）与 $L=60$（实心符号）在 $U_1=5, 10$ 处的数据与 $N_{\mathrm{tot}}^{1/6}$ Bogoliubov 斜率（虚线）。(b) 跨 $L \in \{18,\ldots,60\}$ 与 $U_1 \in \{5,10,50,100\}$ 的重标度内部有效密度 $n_{\mathrm{eff}}(U_1/t)^{-1/3}$ 随 $N_{\mathrm{tot}}$ 的变化，证实可压缩 $N_{\mathrm{tot}}^{2/3}$ 标度（虚线）。(c) $n=2$（$2\theta=512$，$\Delta\tau=0.05$，$L=12\text{--}48$）时 $R_{\mathrm{SF}}(\boldsymbol{K})$ 的有限尺寸过渡。(d) $U_2 = -10^{-3} U_1$（$L=18$）下液滴尺度 $\xi$ 随 $N_{\mathrm{tot}}$ 的变化，显示超过临界粒子数后被压缩为单格点坍缩（$\xi \to 1$）。

图 S2(a) 表明，在固定 $N_{\mathrm{tot}}$ 与 $U_1$ 下，$L=30$ 与 $L=60$（$\xi \ll L$）测得的液滴尺度 $\xi$ 完美重合，确证了独立于环境晶格尺寸的真自束缚态；图 S2(b) 则在 $L \in \{18,\ldots,60\}$ 与 $U_1 \in \{5,10,50,100\}$ 范围内证实了 $n_{\mathrm{eff}} \propto N_{\mathrm{tot}}^{2/3}$ 的可压缩行为。在收敛液滴数据（$\xi < 0.45L$，$N_{\mathrm{tot}} \in [10^3, 10^5]$）上拟合 $\ln\xi = c + \alpha\ln N_{\mathrm{tot}} - \beta\ln U_1$，在 $U_1 = 50$（$\Delta\tau = 0.001$）处得 $\alpha = 0.169(2)$（对应 $\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.338(5)}$），在 $U_1 = 5, 10, 100$ 处分别得 $\alpha = 0.178(3)$、$0.179(4)$、$0.181(12)$，多 $U_1$ 联合拟合得 $\alpha = 0.178(4)$ 与 $\beta = 0.158(4)$，$L=21$（$\Delta\tau = 0.005$，$U_1 \ge 20$）处拟合得 $\alpha = 0.169(6)$ 与 $\beta = 0.196(7)$，均紧密聚集于解析指数 $1/6$ 附近。

上述能量平衡亦阐明了均匀超流与超流液滴之间的有限尺寸过渡。将 $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ 代入 $E_{\mathrm{kin}} + E_{\mathrm{fluct}}$，得到液滴相对 $-3t N_{\mathrm{tot}}$ 的额外能量标度为 $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$，而弱耦合均匀超流（$U_1 n \ll t$）的裸相互作用代价为 $E_{\mathrm{SF}} \sim U_1 N_{\mathrm{tot}}$（在强耦合均匀极限 $U_1 n \gg t$ 下，零点涨落能 $L^2 \sqrt{t U_1 n} = L \sqrt{t U_1 N_{\mathrm{tot}}}$ 只要满足 $\xi < L$ 便始终高于 $E_{\mathrm{drop}}$）。比较 $E_{\mathrm{drop}}$ 与 $E_{\mathrm{SF}}$ 并施加自束缚条件 $\xi \ll L$ 表明，在尺寸为 $L$ 的有限晶格上，当 $U_1 / t \sim \max(N_{\mathrm{tot}}^{-1/2},\, N_{\mathrm{tot}}/L^6)$ 以上时形成液滴在能量上更有利。固定密度 $n = N_{\mathrm{tot}}/L^2$ 时，该过渡尺度 $U_{1,c}(L) \propto L^{-1}$ 随系统尺寸增大系统下移，这正好解释了图 S2(c)（$L = 12\text{--}48$）中 $R_{\mathrm{SF}}(\boldsymbol{K})$ 曲线向左下移的趋势，并留下热力学极限 $L \to \infty$ 下是否存在有限临界值 $U_{1,c} > 0$ 的开放问题。加入弱吸引 $U_2 = -10^{-3} U_1$ 后，一旦 $|U_2|N_{\mathrm{tot}}$ 超过动能尺度，液滴即被压缩为单格点坍缩（$\xi \to 1$）[图 S2(d)]。

### V.B. 笼目平带坍缩与扩展有限尺寸诊断

在 $t > 0$ 的笼目晶格上，对角化三子格跃迁矩阵给出两条色散能带以及位于 $\varepsilon_{\min} = -2t$ 处严格无色散的最低平带 [114]。占据单个六边形六个顶点、振幅交替取 $\psi_m = (-1)^m / \sqrt{6}$（$m = 1,\ldots,6$）的归一化紧致局域本征态（CLS）使向外所有三角形顶点的跃迁振幅完全抵消，严格满足 $\hat H_0 |\psi_{\mathrm{hex}}\rangle = -2t |\psi_{\mathrm{hex}}\rangle$ 且 $\mathrm{IPR} = 1/6$、$C_{\mathrm{NN}} = 1/6$。将全部 $N_{\mathrm{tot}}$ 个玻色子凝聚进单一六格点 CLS，既使动能达到严格极小，又通过局域于六格点大幅抑制相对密度涨落，从而在弱耦合 PSF 之上稳定出六边形坍缩相。

> **FIG. S3. 笼目晶格扩展有限尺寸、有限 $N_b$ 与 $U_2$ 诊断（$t=1$）。** (a) 稀薄填充 $n = 1/18$ 下 $L=6\text{--}36$ 的 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 有限尺寸过渡。(b) $L=12$ 上 $U_1 \in \{1,10,100,1000\}$ 时近邻关联 $C_{\mathrm{NN}}$ 随填充数 $n$ 的变化，展示小 $N_b$ 团簇峰（$C_{\mathrm{NN}} > 1/6$）弛豫至 $C_{\mathrm{NN}} = 1/6$ 六边形 CLS 平台（虚线），随后进入高 $n$ 采样刚性区。(c) $n=2$（$L=12$）时增大吸引 $|U_2|/U_1$ 引起的 PSF 边界 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 下移。(d) $n=2$（$L=12$）沿 $U_1 = 0.1$ 截面追踪 $\mathrm{IPR}$ 与 $C_{\mathrm{NN}}$ 从六边形坍缩（$1/6$）向单格点坍缩（$\mathrm{IPR} \to 1$，$C_{\mathrm{NN}} \to 0$）的演化。

图 S3 汇总了支撑正文图 2 与图 3 的笼目晶格扩展诊断。即便在 $n = 1/18$ 的极稀薄填充下 [图 S3(a)]，$R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 也随 $L = 6\text{--}36$ 增大在 PSF 与六边形坍缩之间干净锐化。在 $L=12$ 上跨填充数扫描时 [图 S3(b)]，极小粒子数（$N_b \lesssim 27\text{--}36$）短暂倾向于更紧致的少格点团簇（$C_{\mathrm{NN}} > 1/6$），随后在近三个数量级的填充范围内严格锁定于 $C_{\mathrm{NN}} = 1/6$ 的 CLS 平台。在 $n \ge 10^3, U_1 \ge 10$ 处的跌落反映固定步长局域更新从均匀试探态弛豫较慢（$\tau_{\mathrm{int}} \sim 10^3\text{--}10^4$），而在中等相互作用 $U_1 \le 1$ 下算至 $L=48$ 的有限尺寸扫描证实了真实的高 $n$ 配对超流 [图 2(e) 插图]。引入吸引相互作用 $U_2 < 0$ 会将 PSF 边界向下推移 [图 S3(c)]，并驱动六边形坍缩转变为单格点坍缩（$\mathrm{IPR} \to 1$，$C_{\mathrm{NN}} \to 0$）[图 S3(d)]。
