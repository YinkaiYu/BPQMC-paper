# 补充材料：无符号问题的玻色投影量子蒙特卡洛

*本文档为 [`SM.tex`](../SM.tex) 的 1 比 1 中文 KaTeX 审阅镜像，与 [`main_zh.md`](main_zh.md) 采用完全一致的规范记号。定稿修改落盘至 `SM.tex` 并通过 `scripts/sync-review.py` 同步校验。*

**作者：** 余荫铠（Yin-Kai Yu）、魏忠超（Zhong-Chao Wei）、李自翔（Zi-Xiang Li）

**基线：** 清洁基线（无 diff 高亮框）。

---

## 审阅目录

- I. 玻色投影量子蒙特卡洛方法细节
  - I.A. Hubbard-Stratonovich 解耦与对称 Trotter 分解
  - I.B. 凝聚态试探波函数的闭合性与构型权重
  - I.C. 等时关联函数与快速矢量更新
  - I.D. 与精确对角化的基准对比
- II. 玻色积和式的时间反演判据与多轨道正定结构
  - II.A. 时间反演配对积和式正性判据
  - II.B. 多轨道试探态与无符号问题参数域
  - II.C. 无符号问题辅助场量子蒙特卡洛方法的统一对比
- III. 三角晶格玻色-哈伯德模型的更多分析
  - III.A. 超流关联量与均匀超流相的热力学极限稳定性
  - III.B. 量子涨落束缚的可压缩超流液滴机制
  - III.C. 有限尺寸渡越行为与总密度吸引相互作用的影响
- IV. 笼目晶格玻色-哈伯德模型的更多分析
  - IV.A. 配对超流的形成机制与热力学极限标度
  - IV.B. 平带六边形坍缩相与吸引单格点坍缩相
- V. BPQMC 开启的代表性阻挫量子多体模型
  - V.A. 方格环交换模型与二维玻色金属之争
  - V.B. 对称性保护玻色整数量子霍尔物态与自旋轨道耦合拓扑相变
  - V.C. 长程偶极原子双层与莫尔激子凝聚体
  - V.D. 关联配对跃迁与阻挫反铁磁赝自旋 XY 磁体
  - V.E. 三维阻挫烧绿石与超笼目平带玻色物态

---

## I. 玻色投影量子蒙特卡洛方法细节

### I.A. Hubbard-Stratonovich 解耦与对称 Trotter 分解

在零温投影量子蒙特卡洛（PQMC）中，相互作用玻色哈密顿量 $\hat H$ 的基态期望值通过将固定粒子数的试探态 $|\Phi_T\rangle$ 沿虚时演化得到：

$$
\langle \hat O \rangle = \lim_{\theta \to \infty} \frac{\langle \Phi_T | e^{-\theta \hat H} \hat O e^{-\theta \hat H} | \Phi_T \rangle}{\langle \Phi_T | e^{-2\theta \hat H} | \Phi_T \rangle}, \tag{S1}
$$

只要 $|\Phi_T\rangle$ 与真实基态具有非零交叠即可收敛。对于定义在 $N$ 格点晶格上的双味玻色子 $\hat a_i$ 与 $\hat b_i$（三角晶格 $N = L^2$，笼目晶格 $N = 3L^2$），在两味粒子数平衡（$N_a = N_b$，总粒子数 $N_{\mathrm{tot}} = 2N_b$，填充数 $n = N_{\mathrm{tot}}/N$）条件下，正文式 (4) 的哈密顿量分为跃迁项与格点相互作用项：

$$
\hat H = \hat H_0 + \hat H_{\mathrm{int}}, \qquad
    \hat H_0 = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right), \qquad
    \hat H_{\mathrm{int}} = U_1 \sum_{i=1}^{N} \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_{i=1}^{N} \left(\hat n_{a,i} + \hat n_{b,i}\right)^2, \tag{S2}
$$

其中 $t > 0$ 为阻挫近邻跃迁，$U_1 \ge 0$ 为排斥相对密度耦合，$U_2 \le 0$ 为吸引总密度耦合。

将总投影长度 $2\theta = N_\tau \Delta\tau$ 等分为 $N_\tau$ 个步长为 $\Delta\tau$ 的切片，每个切片按对称方式分解为 $e^{-\frac{1}{2}\Delta\tau \hat H_0} e^{-\Delta\tau \hat H_{\mathrm{int}}} e^{-\frac{1}{2}\Delta\tau \hat H_0} = e^{-\Delta\tau \hat H} + O(\Delta\tau^3)$，从而消去二阶对易子误差，使全局离散化精度达到 $O(\Delta\tau^2)$ [71, 97, 104, 162]。由于局域密度算符 $\hat n_{a,i}$ 与 $\hat n_{b,i}$ 彼此对易，每个相互作用切片可按格点与通道独立分解。利用高斯 Hubbard-Stratonovich（HS）恒等式 $\int \frac{\mathrm{d}\phi}{\sqrt{2\pi}} e^{-\frac{1}{2}\phi^2 + \alpha_\gamma \phi \hat O_\gamma} = e^{\frac{1}{2}\alpha_\gamma^2 \hat O_\gamma^2}$ [65, 66]，可将两项四次相互作用解耦为涨落的单体势：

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

在固定粒子数下，任意构型交叠均为单粒子矩阵元的有限次多项式，因此两类高斯积分在一切辅助场取值下无条件收敛，不受巨正则系综化学势上界的约束。排斥项 $U_1 \ge 0$ 在 $a, b$ 两味上产生符号相反的虚格点势，吸引项 $U_2 \le 0$ 在两味上产生相同的实格点势。记近邻实对称跃迁矩阵为 $T_{ij} = \Delta\tau t$，$a$ 味上的对角势矩阵为 $V_{ii}(\phi_\ell) = -\mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell} - \sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}$，则两味的单切片演化矩阵构成复共轭对：

$$
\mathcal{B}_{a,\ell}(\phi_\ell) = e^{-\frac{1}{2}T} e^{-V(\phi_\ell)} e^{-\frac{1}{2}T}, \qquad
    \mathcal{B}_{b,\ell}(\phi_\ell) = e^{-\frac{1}{2}T} e^{-V^*(\phi_\ell)} e^{-\frac{1}{2}T} = \mathcal{B}_{a,\ell}(\phi_\ell)^*, \tag{S5}
$$

因此完整单粒子演化矩阵满足 $\mathcal{B}_b(\tau_2,\tau_1) = \mathcal{B}_a(\tau_2,\tau_1)^*$。

### I.B. 凝聚态试探波函数的闭合性与构型权重

为看清凝聚态试探波函数为何能免除指数级积和式计算 [99–102, 106]，考虑全部 $N_b$ 个玻色子共同占据单粒子轨道矢量 $P = (P_1, \ldots, P_N)^{\mathsf{T}} \in \mathbb{C}^N$ 的凝聚态：

$$
|\Phi_T^{(1)}(P)\rangle = \frac{1}{\sqrt{N_b!}} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b} |0\rangle,
    \qquad \hat{\boldsymbol{a}}^\dagger P \equiv \sum_{i=1}^N \hat a_i^\dagger P_i. \tag{S6}
$$

由 $[P_L^\dagger \hat{\boldsymbol{a}}, \hat{\boldsymbol{a}}^\dagger P_R] = P_L^\dagger P_R$ 可知，$\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle$ 中的 $N_b$ 个算符缩并共有 $N_b!$ 项完全相同的贡献 $(P_L^\dagger P_R)^{N_b}$，与归一化因子 $1/N_b!$ 恰好相消，给出

$$
\langle \Phi_T^{(1)}(P_L) | \Phi_T^{(1)}(P_R) \rangle
    = \left(P_L^\dagger P_R\right)^{N_b}. \tag{S7}
$$

对任意单体算符 $\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}$，对易关系 $[\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}, \hat{\boldsymbol{a}}^\dagger] = \hat{\boldsymbol{a}}^\dagger M$ 给出 $e^{-\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}} \hat{\boldsymbol{a}}^\dagger = \hat{\boldsymbol{a}}^\dagger e^{-M} e^{-\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}}$。将该指数算符依次穿过全部 $N_b$ 个产生算符并作用在真空态 $|0\rangle$ 上，可见单体演化将凝聚态直接映为另一凝聚态：

$$
e^{-\hat{\boldsymbol{a}}^\dagger M \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle
    = |\Phi_T^{(1)}(e^{-M} P)\rangle. \tag{S8}
$$

沿所有切片迭代式 (S8)，即可将虚时 $\tau$ 处的右矢与左矢演化为由单粒子矢量 $P_R(\tau) = \mathcal{B}(\tau,0)P$ 与 $P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau)$ 定义的凝聚态。代入式 (S7) 便得到正文式 (1)：$\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle = [P_L^\dagger(\tau) P_R(\tau)]^{N_b} = [P^\dagger \mathcal{B}(2\theta,0) P]^{N_b}$。对满足 $\mathcal{B}_b = \mathcal{B}_a^*$ 的味交换配对乘积态 $|\Phi_T(P)\rangle$ [正文式 (2)]，构型交叠因子化为 $|P^\dagger \mathcal{B}_a(2\theta,0)P|^{2N_b} \ge 0$。若哈密顿量包含跨味跃迁，也可在合并的 $2N$ 维单粒子空间中演化总粒子数凝聚态 $|\tilde\Phi_T(P)\rangle = [(2N_b)!]^{-1/2}(\hat{\boldsymbol{a}}^\dagger P + \hat{\boldsymbol{b}}^\dagger P^*)^{2N_b}|0\rangle$。

### I.C. 等时关联函数与快速矢量更新

在固定辅助场构型 $\phi$ 下，用湮灭算符 $\hat a_i$ 作用在 $|\Phi_T^{(1)}(P_R, N_b)\rangle$ 上会提出因子 $\sqrt{N_b}\,[P_R]_i$ 并将玻色子数减一。结合式 (S7) 与左矢 $\langle \Phi_T^{(1)}(P_L, N_b)| \hat a_j^\dagger$ 求内积，单构型正规序等时格林函数 $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi$ 直接化为两个演化矢量的外积：

$$
\overline{G}_{ij}(\tau)
    = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)}. \tag{S9}
$$

连续执行 $n$ 次相同降阶（$n \le N_b$）即可闭合给出任意正规序 $n$ 体关联：

$$
\langle \hat a_{i_1}^\dagger \cdots \hat a_{i_n}^\dagger \hat a_{j_n} \cdots \hat a_{j_1} \rangle_\phi
    = \frac{N_b(N_b-1)\cdots(N_b-n+1)}{N_b^n}\, \overline{G}_{j_1 i_1} \cdots \overline{G}_{j_n i_n}, \tag{S10}
$$

因此同味密度关联为 $\langle \hat n_{a,i} \hat n_{a,j} \rangle_\phi = \frac{N_b - 1}{N_b} \overline{G}_{ii} \overline{G}_{jj} + \delta_{ij} \overline{G}_{ii}$，而对共轭双味体系有 $\langle \hat n_{a,i} \hat n_{b,j} \rangle_\phi = \overline{G}_{ii} \overline{G}_{jj}^*$ 以及配对关联 $\langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle_\phi = |\overline{G}_{ji}|^2$。

这一矢量结构同时免去了蒙特卡洛更新中的矩阵求逆。改变虚时切片 $\tau$ 上格点 $i$ 处的辅助场会将局域势因子乘上 $1 + \Delta_i$（$\Delta_i = e^{-(h_i'-h_i)} - 1$），仅需 $O(1)$ 标量运算即可求得单粒子交叠比：

$$
r_b = 1 + \frac{\Delta_i [P_R(\tau)]_i [P_L^\dagger(\tau)]_i}{P_L^\dagger(\tau) P_R(\tau)}
    = 1 + \frac{\Delta_i}{N_b} \overline{G}_{ii}(\tau), \tag{S11}
$$

共轭双味体系的多体权重比即为 $|r_b|^{2N_b}$（双格点同步更新同样满足 $r_b^{(ij)} = 1 + (\Delta_i \overline{G}_{ii} + \Delta_j \overline{G}_{jj})/N_b$）。接受更新后只需修改单一分量 $[P_R(\tau)]_i$ 与标量内积 $P_L^\dagger P_R$。沿全部 $N_\tau$ 个切片推进 $P_R$ 与 $P_L^\dagger$ 仅需矩阵-矢量乘法，总扫描复杂度为 $O(N_\tau N^2)$（对稀疏跃迁为 $O(N_\tau N)$）。每隔若干切片将 $P_R(\tau)$ 与 $P_L^\dagger(\tau)$ 归一到单位模长可在完全不影响式 (S9) 和式 (S11) 的前提下防止指数溢出，使大粒子数模拟无需矩阵正交化即可保持稳定 [71, 97, 98, 161, 163]。

### I.D. 与精确对角化的基准对比

图 S1 展示了周期边界 $3\times 3$ 三角团簇与 $2\times 2\times 3$ 笼目团簇上，BPQMC 在排斥相对密度通道（$U_1 > 0, U_2 = 0$）和吸引总密度通道（$U_2 < 0, U_1 = 0$）中与固定粒子数精确对角化（ED，基于 QuSpin 计算 [161, 164]）的对比。从均匀试探轨道 $P_i = 1/\sqrt{N}$ 出发，我们测量动能 $E_{\mathrm{kin}} = t \sum_{\langle ij\rangle}\langle \hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\rangle$、总双占据数 $\langle \hat N_{\mathrm{dbl}}\rangle = \sum_i \langle \hat n_{a,i}\hat n_{b,i}\rangle$ 以及超流结构因子 $S_{\mathrm{SF}}(\boldsymbol{K})$。在所有测试的粒子数扇区与耦合强度下，BPQMC 结果均在分块统计误差范围内与精确基态吻合。

> **FIG. S1. BPQMC 与精确对角化的基准验证。** 空心符号为带标准误差棒的 BPQMC 结果，实线为每味玻色子数 $N_b = 2, 3, 4$ 下的 QuSpin 精确对角化曲线（$t = 1$）。(a),(b) $U_2 = 0$ 时的 $3\times 3$ 三角团簇：单胞动能 $E_{\mathrm{kin}}/L^2$ 与超流结构因子 $S_{\mathrm{SF}}(\boldsymbol{K})$ 随 $U_1/t$ 的变化。(c),(d) $2\times 2\times 3$ 笼目团簇：单胞双占据数 $\langle \hat N_{\mathrm{dbl}}\rangle/L^2$ 随 $U_1/t$ 的变化（$U_2 = 0$）以及 $E_{\mathrm{kin}}/L^2$ 随 $|U_2|/t$ 的变化（$U_1 = 0$）。

---

## II. 玻色积和式的时间反演判据与多轨道正定结构

### II.A. 时间反演配对积和式正性判据

设 $\Theta = U\mathcal{K}$（$U^\dagger U = I$）为满足 $\langle \Theta\phi | \Theta\psi \rangle = \langle \phi | \psi \rangle^*$ 的反幺正时间反演算符。当每个 HS 解耦切片都与 $\Theta$ 对易时，完整单粒子演化矩阵 $\mathcal{B} \equiv \mathcal{B}(2\theta,0)$ 亦与 $\Theta$ 对易，因而满足

$$
\langle \Theta\phi | \mathcal{B} | \Theta\psi \rangle = \langle \phi | \mathcal{B} | \psi \rangle^*. \tag{S12}
$$

考察正文式 (2) 中的时间反演配对试探态 $|\Phi_T(P)\rangle = \mathcal{N}(\hat{\boldsymbol{\psi}}^\dagger P_1)^{N_b}(\hat{\boldsymbol{\psi}}^\dagger P_2)^{N_b}|0\rangle$，其中 $P_1 \equiv P$、$P_2 \equiv \Theta P$，$\mathcal{N} > 0$ 为实归一化常数。在允许混合各模式、与 $\Theta$（$\Theta^2 = \pm I$）对易的一般多模演化算符 $\hat U(2\theta,0)$ 下，将全部 $2N_b$ 个玻色子缩并后，多体交叠直接表为由单粒子跃迁振幅 $M_{\sigma\sigma'} \equiv P_\sigma^\dagger \mathcal{B} P_{\sigma'}$（$\sigma, \sigma' = 1, 2$）构成的 $2N_b \times 2N_b$ 分块矩阵积和式 [99, 101, 106]：

$$
\langle \Phi_T(P) | \hat U(2\theta,0) | \Phi_T(P) \rangle
    = \mathcal{N}^2 \operatorname{per}\begin{pmatrix} M_{11} J_{N_b} & M_{12} J_{N_b} \\ M_{21} J_{N_b} & M_{22} J_{N_b} \end{pmatrix}, \tag{S13}
$$

其中 $J_{N_b}$ 为元素全为 $1$ 的 $N_b \times N_b$ 矩阵。将 $\Theta P_1 = P_2$ 与 $\Theta P_2 = \pm P_1$（对应 $\Theta^2 = \pm I$）代入式 (S12) 一步可得

$$
M_{22} = \langle \Theta P_1 | \mathcal{B} | \Theta P_1 \rangle = M_{11}^*, \qquad
    M_{12}^* = \langle \Theta P_1 | \mathcal{B} | \Theta P_2 \rangle = \pm \langle P_2 | \mathcal{B} | P_1 \rangle = \pm M_{21}. \tag{S14}
$$

在式 (S13) 的积和式中，每个置换将上分块的 $k$ 行（$0 \le k \le N_b$）映入右列分块，并同时将下分块的 $k$ 行映入左列分块；跨块行列的选取方式共有 $\binom{N_b}{k}^2$ 种，块内全同元素的排列给出 $(N_b!)^2$。记 $\alpha = M_{11}$、$\beta = M_{12}$，代入式 (S14) 即得

$$
\begin{aligned}
    \langle \Phi_T(P) | \hat U(2\theta,0) | \Phi_T(P) \rangle
    &= \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 (M_{11} M_{22})^{N_b - k} (M_{12} M_{21})^k \\
    &= \mathcal{N}^2 (N_b!)^2 \sum_{k=0}^{N_b} \binom{N_b}{k}^2 (\pm 1)^k |\alpha|^{2(N_b - k)} |\beta|^{2k}.
\end{aligned} \tag{S15}
$$

当 $\Theta^2 = +I$ 时，式 (S15) 中的每一项对任意 $N_b \ge 1$ 均非负，定理 1 得证。特别地，当轨道 $P$ 本身满足 $\Theta$ 不变性（$\Theta P = P$）时，$|\Phi_T(P)\rangle = \mathcal{N}(\hat{\boldsymbol{\psi}}^\dagger P)^{2N_b}|0\rangle$ 自然退化为总玻色子数为偶数 $2N_b$ 的单轨道凝聚态；此时 $\alpha = \beta = P^\dagger \mathcal{B} P \in \mathbb{R}$，且 $\sum_{k=0}^{N_b}\binom{N_b}{k}^2 = \binom{2N_b}{N_b}$，由式 (S15) 直接回到 $[P^\dagger \mathcal{B} P]^{2N_b} \ge 0$。等价地，将任意轨道按 $\Theta$ 实分量分解为 $P = u + \mathrm{i}v$ 与 $\Theta P = u - \mathrm{i}v$（$\Theta u = u, \Theta v = v$），配对产生算符满足 $(\hat{\boldsymbol{\psi}}^\dagger P)(\hat{\boldsymbol{\psi}}^\dagger \Theta P) = (\hat{\boldsymbol{\psi}}^\dagger u)^2 + (\hat{\boldsymbol{\psi}}^\dagger v)^2$，清晰表明双轨道时间反演配对与偶数粒子单轨道凝聚（$v = 0$）具有完全相同的代数根源。

### II.B. 多轨道试探态与无符号问题参数域

下面进一步考察占据 $M$ 条不同单粒子轨道的一般多轨道试探态（如碎裂凝聚态或局域 Mott Fock 态），其权重正性取决于两类对称性结构：

1. *伙伴解耦的时间反演对称体系（$\mathcal{B} = \mathcal{B}_a \oplus \mathcal{B}_a^*$）：* 只要 $\Theta$ 交换两个无单粒子跨区跃迁的玻色扇区［如正文式 (4) 的双味玻色-哈伯德模型及一般的密度耦合双组分体系］，多体演化算符即因子化为 $\hat U(2\theta,0) = \hat U_a(2\theta,0) \otimes \hat U_b(2\theta,0)$（其中 $\hat U_b = \hat\Theta \hat U_a \hat\Theta^{-1}$）。因此，对任意 $N_b$ 玻色子试探波函数 $|\Psi\rangle_a$——涵盖 $M$ 轨道乘积态 $\prod_{m=1}^{M}(\hat{\boldsymbol{a}}^\dagger P_m)^{n_m}|0\rangle$、局域 Mott Fock 态或关联叠加态——将其与时间反演共轭态 $|\Psi^*\rangle_b = \hat\Theta|\Psi\rangle_a$ 配对后，构型交叠恒为非负模平方：

$$
\left({}_a\langle\Psi| \otimes {}_b\langle\Psi^*|\right) \hat U(2\theta,0) \left(|\Psi\rangle_a \otimes |\Psi^*\rangle_b\right)
    = \bigl|\langle \Psi | \hat U_a(2\theta,0) | \Psi \rangle\bigr|^2 \ge 0. \tag{S16}
$$

权重非负性因此对任意轨道数 $M$ 均成立。取单轨道凝聚态（$M = 1$）可借助凝聚态闭合性把 $M$ 轨道积和式化为 $O(N_\tau N^2)$ 矢量传播，而紧凑的多凝聚态叠加（$M \ll N_b$）同样保持无符号问题。（类似地，对满足虚时反射对称且切片厄米的通道 $\hat U(2\theta,0) = \hat L^\dagger \hat L$，交叠 $\|\hat L|\Phi_T\rangle\|^2 \ge 0$ 对任意多轨道试探态亦恒非负。）

2. *混合各模式的一般 $\Theta^2 = +I$ 演化算符：* 当跨伙伴单粒子项混合所有模式且与 $\Theta$（$\Theta^2 = +I$）对易时，在 $\Theta$ 不变基矢（$\Theta |e_\mu\rangle = |e_\mu\rangle$）下，$\mathcal{B}$ 对应一般的实可逆演化矩阵 $\tilde{\mathcal{B}}$。在 $\Theta^2 = -I$ 的费米 PQMC 中，行列式的乘法性允许同时占据任意 $2M$ 条 Kramers 配对轨道而保持 $\det[P^\dagger \mathcal{B} P] \ge 0$ [71, 74]。玻色积和式则不具乘法性 [99, 106]：令两条正交的 $\Theta$ 不变实轨道 $u$ 与 $v$ 取偶数占据构成四玻色子态 $|\Phi_T\rangle \propto (\hat{\boldsymbol{\psi}}^\dagger u)^2 (\hat{\boldsymbol{\psi}}^\dagger v)^2 |0\rangle$，在实正交旋转 $\tilde{\mathcal{B}} = \frac{1}{\sqrt{2}}\left(\begin{smallmatrix} 1 & 1 \\ -1 & 1 \end{smallmatrix}\right) \in \mathrm{SO}(2)$ 下有

$$
\operatorname{per}\begin{pmatrix} \tilde{\mathcal{B}}_{uu} J_2 & \tilde{\mathcal{B}}_{uv} J_2 \\ \tilde{\mathcal{B}}_{vu} J_2 & \tilde{\mathcal{B}}_{vv} J_2 \end{pmatrix}
    = 4\left(\tilde{\mathcal{B}}_{uu}^2 \tilde{\mathcal{B}}_{vv}^2 + 4\tilde{\mathcal{B}}_{uu}\tilde{\mathcal{B}}_{vv}\tilde{\mathcal{B}}_{uv}\tilde{\mathcal{B}}_{vu} + \tilde{\mathcal{B}}_{uv}^2 \tilde{\mathcal{B}}_{vu}^2\right) = -2 < 0. \tag{S17}
$$

因此在仅由 $\Theta^2 = +I$ 保护的一般跨模混合演化下，正文式 (2) 给出了保证构型权重非负的极大普适试探流形。

将定理 1 应用于正文式 (4) 的双味玻色-哈伯德哈密顿量，亦可确定其在 $(U_1, U_2)$ 平面上的无符号问题耦合域。在 $(U_1 \ge 0, U_2 \le 0)$ 象限内，味交换时间反演 $\Theta = \sigma_x \mathcal{K}$（$\Theta^2 = +I$）保证对一切 $N_b \ge 1$ 权重非负。在双吸引象限 $(U_1 \le 0, U_2 \le 0)$ 内，式 (S3) 与式 (S4) 的两个 HS 辅助场均为实势场并保持普通复共轭 $\Theta = \mathcal{K}$（$\Theta^2 = +I$），对任意实轨道 $P$ 与偶数粒子数 $N_a, N_b$ 同样给出非负权重 $[P^{\mathsf{T}}\mathcal{B}_a P]^{N_a}[P^{\mathsf{T}}\mathcal{B}_b P]^{N_b} \ge 0$（其基态坍缩至单个格点）。而在 $U_2 > 0$ 半平面（无论 $U_1$ 正负），不存在粒子数守恒的 $\Theta^2 = +I$ 无符号解耦：直接解耦总密度会引入破坏一切反幺正对称性的虚标量势 $\mathrm{i}\phi_2 I_2$；利用玻色自旋恒等式 $(\hat n_{a,i}+\hat n_{b,i})^2 = \sum_{\alpha=x,y,z}(\hat\psi_i^\dagger \sigma_\alpha \hat\psi_i)^2 - 2(\hat n_{a,i}+\hat n_{b,i})$ 改写则至少需要两个排斥虚泡利场（$\mathrm{i}\phi_x\sigma_x + \mathrm{i}\phi_y\sigma_y$），而任意 $\Theta^2 = +I$ 算符下 $\Theta$-奇的 $2\times 2$ 厄米矩阵空间仅为一维，这类多分量虚泡利场仅能与 $\Theta = \mathrm{i}\sigma_y\mathcal{K}$（$\Theta^2 = -I$）对易。

### II.C. 无符号问题辅助场量子蒙特卡洛方法的统一对比

为将固定粒子数 BPQMC 置于更宏大的方法学图景中审视，将量子统计（费米子与玻色子）和统计系综（有限温巨正则求迹与零温固定粒子数投影）张成的无符号问题辅助场量子蒙特卡洛四个象限作统一对比极具启发性，核心结构汇总于表 S1。

在费米体系中，泡利不相容原理将单模占据数限制在 $0$ 与 $1$，由此决定了有限温与零温两种框架的数学结构：

1. *有限温费米 AFQMC：* 对全部费米 Fock 态求巨正则热力学迹 $\operatorname{Tr} e^{-\beta(\hat H - \mu\hat N)}$ 给出行列式权重 $\det[I + \mathcal{B}(\beta,0)]$（或在配对 Majorana 表象下给出 Pfaffian）；该迹在任意化学势与辅助场构型下均严格收敛，单次扫描更新复杂度为 $O(N_\tau N^3)$ [67, 68, 70, 71]。由于费米行列式或 Pfaffian 可随辅助场连续穿越零点而变号，一般 Majorana 表象下的对称性分类证明，保证权重恒非负需要至少两个彼此反对易的 Majorana 时间反演对称性，即 Kramers 类 $\{-,-\}$（其中 $\Theta_1\Theta_2$ 生成 $\mathrm{U}(1)$ 粒子数守恒，在粒子数守恒复费米子表象下退化为单一 $\Theta^2 = -I$ Kramers 配对判据 [74]）与 Majorana 类 $\{+,-\}$ [77, 79, 81]，并进一步拓展至分裂正交群、Majorana 反射正定性、半群收缩与 Pfaffian 正定结构 [78, 80, 85, 86]。
2. *零温费米 PQMC：* 对 $N_f$ 费米子 Slater 行列式试探态 $|\Phi_T\rangle = \prod_{m=1}^{N_f}(\hat{\boldsymbol{c}}^\dagger P_m)|0\rangle$（$P \in \mathbb{C}^{N\times N_f}$）作基态投影，构型交叠归结为 $N_f \times N_f$ 行列式 $\det[P^\dagger \mathcal{B}(2\theta,0)P]$（对配对试探态则为 Majorana Pfaffian 交叠）[71, 77, 97, 98]。由于泡利不相容原理要求 $N_f$ 条正交单粒子轨道，虚时传播与 QR/SVD 正交稳定化在有限填充（$N_f \propto N$）下呈三次方标度 $O(N_\tau N N_f^2)$。其无符号问题对称性同样由 Kramers 类 $\{-,-\}$ 与 Majorana 类 $\{+,-\}$（以及反射正定性与分裂正交群结构）统摄 [74, 77–80]；在粒子数守恒的 Kramers 类（$\Theta^2 = -I$）中，将占据列配为 $(P_m, \Theta P_m)$ 可保证 $\det[P^\dagger \mathcal{B} P] \ge 0$，对单对轨道而言费米反对称交换恰抵消 $-\beta^*$ 而给出 $|\alpha|^2 + |\beta|^2 \ge 0$。

过去四十年来，有限温费米 AFQMC 与零温费米 PQMC 共同构成了强关联电子物理的旗舰级无偏数值基石，在赝能隙与奇异金属热力学、二维哈伯德基态基准、Dirac 与解禁闭量子临界点、$\mathrm{SU}(2N)$ 量子磁性、巡游反铁磁与向列量子临界性以及二维非常规超导配对等重大前沿问题上持续取得决定性突破 [70–72, 74, 75, 77–79, 81–84, 163, 165–169]。

在玻色体系中，无上限的单模占据数（$0, 1, 2, \ldots$）从根本上改变了热力学求迹的收敛性质与零温基态投影所需的对称性类别：

3. *有限温巨正则玻色 BAFQMC：* 在 $\operatorname{Tr} e^{-\beta(\hat H - \mu\hat N)}$ 中对无上限玻色占据数求和使每个单模贡献无穷几何级数，给出逆行列式权重 $[\det(I - \mathcal{B}(\beta,0))]^{-1}$，扫描复杂度为 $O(N_\tau N^3)$，且要求所有辅助场构型满足谱半径求迹收敛条件 $\rho(\mathcal{B}) < 1$（由此限定化学势低于无相互作用能带底并要求热稳定排斥通道）[95, 96, 103, 104]。在这一收敛域内 $\det(I - \mathcal{B})$ 永不为零，因此无论 $\Theta^2 = +I$ 还是 $\Theta^2 = -I$ 的反幺正时间反演对称性（以及玻色反射正定性）均可将非实本征值配对为 $|1 - \lambda|^2 > 0$ 并把实本征值约束在 $1$ 以下，在几何阻挫晶格上严格保证热力学权重恒正 [95]。
4. *零温固定粒子数玻色 BPQMC（本工作）：* 直接在固定粒子数扇区作基态投影，用单粒子振幅的有限次多项式取代无穷几何级数，从而彻底解除化学势上界与求迹收敛限制，在任意玻色子密度及吸引或排斥相互作用通道中均无条件良定义。更重要的是，由于玻色子不受泡利不相容原理束缚，每味全部 $N_b$ 个玻色子均可凝聚于同一试探轨道矢量之中，在单体虚时演化下保持单矢量闭合而无需正交矩阵分解或矩阵求逆，将扫描计算复杂度从三次方 $O(N_\tau N^3)$ 降至平方量级 $O(N_\tau N^2)$（局域更新仅需 $O(1)$）。与此同时，玻色对称交换以积和式取代行列式，将无符号问题所需的时间反演类由 $\Theta^2 = -I$ 反转为 $\Theta^2 = +I$。事实上，在 $\Theta^2 = -I$ 下，反幺正性迫使 $\langle P | \Theta P \rangle = \langle \Theta(\Theta P) | \Theta^2 P \rangle = -\langle P | \Theta P \rangle = 0$（排除 $\Theta$ 不变单轨道凝聚态），并在配对态中令 $M_{21} = -\beta^*$，使 $N_b = 1$ 的费米行列式与玻色积和式呈现鲜明对比：

$$
\det\begin{pmatrix} \alpha & \beta \\ -\beta^* & \alpha^* \end{pmatrix} = |\alpha|^2 + |\beta|^2 \ge 0, \qquad
    \operatorname{per}\begin{pmatrix} \alpha & \beta \\ -\beta^* & \alpha^* \end{pmatrix} = |\alpha|^2 - |\beta|^2. \tag{S18}
$$

费米反对称性依赖 $\Theta^2 = -I$ 来抵消 $-\beta^*$，而玻色对称性将各交换路径同号相加，因而需要 $\Theta^2 = +I$（$M_{21} = +\beta^*$）以使跨轨道跃迁以 $|\alpha|^2 + |\beta|^2 \ge 0$ 相长叠加 [式 (S15)]。

**表 S1.** 跨越量子统计与统计系综的四类无符号问题辅助场量子蒙特卡洛方法统一对比。费米体系中的 $\{\pm,\pm\}$ 表示彼此反对易的 Majorana 时间反演对称类 [79, 81]，其中 Kramers 类 $\{-,-\}$ 在 $\mathrm{U}(1)$ 粒子数守恒时约化为单一 $\Theta^2 = -I$ [74]；玻色体系中的 $\{+\}$ 与 $\{-\}$ 表示满足 $\Theta^2 = +I$ 或 $-I$ 的单一时间反演对称性。

| 方法框架 | 统计系综 | 构型权重 | 扫描代价 | 无符号问题对称类 |
| :--- | :--- | :--- | :--- | :--- |
| 费米 AFQMC [67, 74, 79, 81] | 巨正则系综（$T > 0$） | $\det[I + \mathcal{B}]$ 或 $\operatorname{Pf}$ | $O(N_\tau N^3)$ | Kramers 类 $\{-,-\}$，Majorana 类 $\{+,-\}$ |
| 费米 PQMC [77, 79, 97] | 基态投影（$T = 0$） | $\det[P^\dagger \mathcal{B} P]$ 或 $\operatorname{Pf}$ | $O(N_\tau N N_f^2)$ | Kramers 类 $\{-,-\}$，Majorana 类 $\{+,-\}$ |
| 玻色 BAFQMC [95, 96] | 巨正则系综（$T > 0$，$\rho(\mathcal{B})<1$） | $[\det(I - \mathcal{B})]^{-1}$ | $O(N_\tau N^3)$ | $\{+\}$ 或 $\{-\}$（$\Theta^2 = \pm I$） |
| 玻色 BPQMC（本工作） | 固定 $N_{\mathrm{tot}}$（$T = 0$，任意填充 $n$） | $[P^\dagger \mathcal{B} P]^{N_b}$ 或 $\operatorname{per}[P^\dagger \mathcal{B} P]$ | $O(N_\tau N^2)$ | $\Theta^2 = +I$（粒子数守恒） |

正如有限温 AFQMC 与零温 PQMC 的结合奠定了强关联费米多体系统无偏数值计算的完整版图，有限温 BAFQMC [95] 与固定粒子数 $O(N_\tau N^2)$ BPQMC 的结合补齐了辅助场量子蒙特卡洛的玻色半壁江山，为大规模研究二维及更高维阻挫玻色-哈伯德相图、平带与自旋轨道耦合凝聚物态、自束缚量子液滴以及玻色量子相变开辟了广阔前景。

---

## III. 三角晶格玻色-哈伯德模型的更多分析

### III.A. 超流关联量与均匀超流相的热力学极限稳定性

在晃动光学晶格与非常规高轨道光学晶格实验中实现的阻挫跃迁 $t > 0$ 三角晶格上 [10, 19, 20, 31]，单粒子色散 $\varepsilon_{\boldsymbol{k}} = t |1 + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_1} + e^{\mathrm{i}\boldsymbol{k}\cdot\boldsymbol{a}_2}|^2 - 3t$ 将能带极大值 $+6t$ 置于 $\boldsymbol{\Gamma}$ 点，并在布里渊区角点 $\pm\boldsymbol{K}$ 处取简并极小值 $\varepsilon_{\min} = -3t$ [图 S2(a)]。为探测阻挫凝聚及其在 $L \to \infty$ 极限下的稳定性，我们测量单粒子超流关联函数、结构因子以及无量纲关联长度比：

$$
C_{\mathrm{SF}}(\boldsymbol{r}) = \frac{1}{N} \sum_{i=1}^{N} \langle \hat a_i^\dagger \hat a_{i+\boldsymbol{r}} + \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \rangle, \qquad
    S_{\mathrm{SF}}(\boldsymbol{k}) = \frac{1}{N^2} \sum_{i,j=1}^{N} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j \rangle, \qquad
    R_{\mathrm{SF}}(\boldsymbol{K}) = 1 - \frac{S_{\mathrm{SF}}(\boldsymbol{K}+\delta\boldsymbol{k})}{S_{\mathrm{SF}}(\boldsymbol{K})}, \tag{S19}
$$

其中 $\delta\boldsymbol{k}$ 为偏离 $\boldsymbol{K}$ 点的最小倒格矢步长。在具有长程序的 $\pm\boldsymbol{K}$ 超流相中，随体系尺寸增大，$S_{\mathrm{SF}}(\boldsymbol{K})$ 保持有限值而 $S_{\mathrm{SF}}(\boldsymbol{K}+\delta\boldsymbol{k}) \to 0$，从而驱动 $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$。

如图 S2(b),(c) 所示，弱 $U_1$ 均匀超流相在第一布里渊区六个角点 $\pm\boldsymbol{K}$ 处形成尖锐 Bragg 凝聚峰；将环面最大距离 $r = L/2$ 处的长程超流关联 $C_{\mathrm{SF}}(L/2)/n$ 对 $1/L$ 作热力学极限外推，证实体系在 $L \to \infty$ 时保持近乎完全的宏观凝聚（$C_{\mathrm{SF}}(L/2)/n \to 0.99$ 且 $R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$）。$\pm\boldsymbol{K}$ 两支凝聚振幅的相干叠加会诱导出正比于超流序的微弱 $2\boldsymbol{K} \equiv -\boldsymbol{K}$ 密度谐波，而密度波与配对关联长度比在渡越区均比 $R_{\mathrm{SF}}(\boldsymbol{K})$ 更快衰减，排除了其间存在独立超固相或配对超流相的可能 [4–6, 9]。

> **FIG. S2. 三角晶格阻挫 $\pm\boldsymbol{K}$ 色散与均匀超流稳定性（$t=1$）。** (a) 沿 $\boldsymbol{\Gamma}\to\boldsymbol{M}\to\boldsymbol{K}\to\boldsymbol{\Gamma}$ 的单玻色子色散 $\varepsilon(\boldsymbol{k})/t$（$t > 0$），在布里渊区角点 $\pm\boldsymbol{K}$ 处达到简并全局极小值 $-3t$（插图为第一布里渊区等高线图）。(b) 均匀超流相（$L=36$，$n=1$，$U_1=0.05$）的动量空间结构因子 $S_{\mathrm{SF}}(\boldsymbol{k})$，在 $\pm\boldsymbol{K}$ 处呈现六个尖锐 Bragg 峰。(c) $n=2$ 时长程超流关联 $C_{\mathrm{SF}}(L/2)/n$ 对 $1/L$ 的热力学极限外推（$L=12$ 至 $42$），对比均匀超流序的持续存在与超流液滴区全局相干的消失。

### III.B. 量子涨落束缚的可压缩超流液滴机制

为定量刻画自束缚液滴的空间结构，我们测量逆参与率

$$
\mathrm{IPR} = \frac{1}{N_b^2} \sum_{i=1}^{N} \langle \hat n_{a,i}^2 \rangle, \qquad
    \xi = \mathrm{IPR}^{-1/2}, \qquad
    n_{\mathrm{eff}} = \frac{N_{\mathrm{tot}}}{\xi^2}, \tag{S20}
$$

它直接给出局域态的特征线性尺度 $\xi$ 与内部玻色子密度 $n_{\mathrm{eff}}$。（在极小粒子数下，扣除格点对易子贡献 $\sum_i \langle \hat n_{a,i}\rangle/N_b^2 = 1/N_b$ 可消去散粒噪声底；而在 $N_{\mathrm{tot}} \ge 10^3$ 的稠密液滴中，两种定义差异小于百分之一。）图 S3(a) 的实空间总密度关联 $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}}\rangle/n^2$（$\hat n_i = \hat n_{a,i} + \hat n_{b,i}$）证实质量密度与正文图 1(c) 中的 $120^\circ$ 超流相位关联共局域在同一个圆形自束缚核心内；图 S3(b) 对比 $L = 30$ 至 $60$ 六种晶格尺寸进一步表明，只要 $\xi \ll L$，$\xi$ 仅取决于 $N_{\mathrm{tot}}$ 与 $U_1$，对外部晶格尺寸完全不敏感。

> **FIG. S3. 三角晶格超流液滴的自束缚结构、晶格尺寸独立性与可压缩标度（$t=1$）。** (a) 自束缚液滴的实空间二维总密度关联 $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}}\rangle/n^2$（$L=36$，$n=32$，$U_1=5$），与正文图 1(c) 的 $120^\circ$ 超流核心完全共局域。(b) 固定 $U_1=10$（$U_2=0$）下，跨越 $L=30$ 至 $60$ 六种晶格尺寸的液滴尺度 $\xi$ 随 $N_{\mathrm{tot}}$ 的变化，吻合 $N_{\mathrm{tot}}^{1/6}$ Bogoliubov 幂律（虚线）。(c) 强耦合区（$L=21$，$U_1 = 50$ 至 $100$）重标度内部密度 $n_{\mathrm{eff}}(U_1/t)^{-1/3}$ 随 $N_{\mathrm{tot}}$ 的数据坍缩，证实可压缩 $N_{\mathrm{tot}}^{2/3}$ 标度（虚线）。

自束缚现象与幂律可压缩性的物理机制可由面积 $A \sim \xi^2$、内部密度 $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$ 液滴核心内的 Bogoliubov 涨落理论清晰阐明 [11, 107, 112, 121, 128]。不同于吸引-排斥双组分玻色气体或偶极气体中由平均场吸引与量子涨落排斥平衡从而钉扎在饱和密度的常规不可压缩 Lee-Huang-Yang 量子液滴 [11, 108–112, 121–123, 126, 128]，此处的自束缚在 $U_2 = 0$、纯排斥相对密度耦合 $U_1 > 0$ 下产生。将围绕 $\boldsymbol{K}$ 点凝聚态的激发分解为总密度模式与反对称相对密度模式 $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}} - \hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$，排斥相互作用 $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ 在相对通道中给出二次型哈密顿量

$$
\hat H_{\mathrm{Bog}} = \sum_{\boldsymbol{q} \neq 0} \left[ \left(\epsilon_{\boldsymbol{q}} + 2U_1 n_{\mathrm{eff}}\right) \hat d_{\boldsymbol{q}}^\dagger \hat d_{\boldsymbol{q}} + U_1 n_{\mathrm{eff}} \left(\hat d_{\boldsymbol{q}}^\dagger \hat d_{-\boldsymbol{q}}^\dagger + \hat d_{\boldsymbol{q}} \hat d_{-\boldsymbol{q}}\right) + U_1 n_{\mathrm{eff}} \right], \tag{S21}
$$

其中 $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}} - \varepsilon_{\boldsymbol{K}} \ge 0$，常数项 $\sum_{\boldsymbol{q}\neq 0} U_1 n_{\mathrm{eff}} \approx U_1 N_{\mathrm{tot}}$ 代表无关联凝聚态中泊松粒子数涨落带来的广延排斥代价。通过变换 $\hat d_{\boldsymbol{q}} = u_{\boldsymbol{q}} \hat\gamma_{\boldsymbol{q}} + v_{\boldsymbol{q}} \hat\gamma_{-\boldsymbol{q}}^\dagger$ 对角化 $\hat H_{\mathrm{Bog}}$，可得有能隙相对密度准粒子色散 $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$ 及基态零点能修正 $\frac{1}{2}\sum_{\boldsymbol{q}\neq 0}(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}})$。在强耦合区 $U_1 n_{\mathrm{eff}} \gg t \ge \epsilon_{\boldsymbol{q}}$（且相对模式耗散微弱 $U_1 < t n_{\mathrm{eff}}$）下，按小量 $\epsilon_{\boldsymbol{q}}/(U_1 n_{\mathrm{eff}})$ 展开得到

$$
\frac{1}{2}\left(\omega_{\boldsymbol{q}} - \epsilon_{\boldsymbol{q}} - 2U_1 n_{\mathrm{eff}}\right)
    = -U_1 n_{\mathrm{eff}} + \sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}} - \frac{1}{2}\epsilon_{\boldsymbol{q}} + O\!\left(\frac{\epsilon_{\boldsymbol{q}}^{3/2}}{\sqrt{U_1 n_{\mathrm{eff}}}}\right). \tag{S22}
$$

首项 $-U_1 n_{\mathrm{eff}}$ 逐模抵消了无关联泊松排斥能 $U_1 N_{\mathrm{tot}}$，直观展示了局域两味锁定如何消除广延相互作用代价。对液滴内部支撑的全部 $A \sim \xi^2$ 个空间模式求次领头正零点能 $\sqrt{U_1 n_{\mathrm{eff}} \epsilon_{\boldsymbol{q}}}$ 之和，则给出随液滴收缩而减小的总涨落能 $E_{\mathrm{fluct}}(\xi) \sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} = \xi \sqrt{t U_1 N_{\mathrm{tot}}}$。将这一向内束缚能与向外动能弯曲代价 $E_{\mathrm{kin}}(\xi) \sim t N_{\mathrm{tot}}/\xi^2$ 之和对 $\xi$ 极小化，即得正文式 (5) 的普适标度律 $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ 与 $n_{\mathrm{eff}} \sim (U_1/t)^{1/3} N_{\mathrm{tot}}^{2/3}$，与正文图 1(f) 及图 S3(c) 的数据坍缩完全一致。

### III.C. 有限尺寸渡越行为与总密度吸引相互作用的影响

将最优半径 $\xi \sim (t/U_1)^{1/6} N_{\mathrm{tot}}^{1/6}$ 代回 $E_{\mathrm{kin}} + E_{\mathrm{fluct}}$ 可见，自束缚液滴高于能带底 $-3t N_{\mathrm{tot}}$ 的额外能量为次广延的 $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$，而遍布全晶格 $L^2$ 个格点的均匀凝聚态则携带广延的相互作用能。因此，在固定填充 $n = N_{\mathrm{tot}}/L^2$ 下，更大尺寸的体系包含更多玻色子，在更弱的耦合 $U_1$ 下便倾向于形成自束缚液滴，使渡越耦合 $U_{1,c}(L)$ 随 $L$ 从 $12$ 增至 $48$ 系统地向小 $U_1$ 方向移动 [正文图 1(e)]——在中等晶格尺寸上经历较陡的中间耦合 $U_1 n/t$ Bogoliubov 渡越，并在渐近弱耦合区 $U_1 n \ll t$ 中趋向 $U_{1,c}(L)/t \sim n^{-1/2} L^{-1}$ [11, 110, 112]。最后，加入总密度吸引 $U_2 < 0$ 会引入与动能压强同具 $1/\xi^2$ 标度的吸引能 $\sim -|U_2| N_{\mathrm{tot}}^2 / \xi^2$；一旦 $|U_2| N_{\mathrm{tot}} \gtrsim t$，吸引作用即压倒动能压强并将液滴压缩至单个格点（$\xi \to 1$），如图 S4 所示。

> **FIG. S4. 吸引相互作用 $U_2$ 下三角晶格超流液滴的压缩坍缩（$t=1$）。** $L=18$ 三角晶格在弱总密度吸引 $U_2 = -10^{-3} U_1$ 下液滴尺度 $\xi$ 随总玻色子数 $N_{\mathrm{tot}}$ 的变化，展示当 $|U_2| N_{\mathrm{tot}} \gtrsim t$ 时液滴迅速压缩至单个晶格格点（$\xi \to 1$，点线）。

---

## IV. 笼目晶格玻色-哈伯德模型的更多分析

### IV.A. 配对超流的形成机制与热力学极限标度

在阻挫跃迁 $t > 0$ 的笼目晶格上，三子格跃迁矩阵给出两条色散上能带以及严格位于 $\varepsilon_{\mathrm{flat}} = -2t$、在 $\boldsymbol{\Gamma}$ 点具有二次能带触碰的平直最低能带 [图 S5(a)] [8, 21, 30, 113, 170–173]。平带中单个玻色子群速度为零且具有宏观简并，单粒子超流极易被相互作用摧毁 [8, 114, 132–135, 174]。在排斥相互作用 $U_1 \sum_i (\hat n_{a,i} - \hat n_{b,i})^2$ 下，同格点异味配对态 $|1_a 1_b\rangle_i = \hat a_i^\dagger \hat b_i^\dagger |0\rangle$ 满足 $(\hat n_{a,i} - \hat n_{b,i})|1_a 1_b\rangle_i = 0$，处于零相互作用能子空间；相反，单个玻色子独自跃迁至近邻格点会在两个格点上产生味失衡，付出中间态激发能 $\Delta E = 2U_1$。由键 $\langle ij\rangle$ 上的二阶微扰论可知，一味玻色子虚跃迁后另一味紧随其后的协同过程产生如下有效配对跃迁振幅 [115, 116, 131, 174]：

$$
t_{\mathrm{pair}}^{\mathrm{eff}} = \frac{t^2}{0 - 2U_1} + \frac{t^2}{0 - 2U_1} = -\frac{t^2}{U_1} < 0. \tag{S23}
$$

由于该有效配对跃迁振幅为负号，几何阻挫在双玻色子配对通道中被彻底解除，笼目三能带谱整体上下翻转，从而为复合 $ab$ 玻色子对在零质心动量 $\boldsymbol{\Gamma} = \boldsymbol{0}$ 处打开唯一的色散能带极小点 [图 S5(b)]。

> **FIG. S5. 沿 $\boldsymbol{\Gamma}\to\boldsymbol{M}\to\boldsymbol{K}\to\boldsymbol{\Gamma}$ 路径的笼目平带阻挫与配对通道阻挫解除。** (a) 笼目晶格三能带单玻色子色散 $\varepsilon_n(\boldsymbol{k})/t$（$t > 0$），在整个布里渊区内具有严格位于 $\varepsilon_{\mathrm{flat}} = -2t$ 的平直最低能带。(b) 二阶虚协同跃迁 $t_{\mathrm{pair}}^{\mathrm{eff}} = -t^2/U_1 < 0$ 产生的复合 $ab$ 对有效色散 $\varepsilon_{\mathrm{pair}}(\boldsymbol{k})/|t_{\mathrm{pair}}^{\mathrm{eff}}|$，能谱上下翻转并在 $\boldsymbol{\Gamma} = \boldsymbol{0}$ 处打开唯一的色散极小点。

为表征缺乏单玻色子凝聚的配对超流序，我们测量配对关联函数、配对结构因子及 $\boldsymbol{\Gamma}$ 点关联长度比：

$$
C_{\mathrm{PSF}}(\boldsymbol{r}) = \frac{1}{N} \sum_{i=1}^{N} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_{i+\boldsymbol{r}} \hat a_{i+\boldsymbol{r}} \rangle, \qquad
    S_{\mathrm{PSF}}(\boldsymbol{k}) = \frac{1}{N^2} \sum_{i,j=1}^{N} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle, \qquad
    R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) = 1 - \frac{S_{\mathrm{PSF}}(\delta\boldsymbol{k})}{S_{\mathrm{PSF}}(\boldsymbol{\Gamma})}. \tag{S24}
$$

由于 $S_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 包含 $i=j$ 的局域项，将 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$ 与长程实空间配对关联 $C_{\mathrm{PSF}}(L/2)/n^2$ 结合可严格检验宏观配对超流性。图 S6(a) 在最高达 $L = 48$（$6912$ 个格点）的体系尺寸上对 $1/L$ 作外推，证实 $C_{\mathrm{PSF}}(L/2)/n^2$ 在热力学极限下收敛至有限配对凝聚密度 $\approx 0.28$ 且 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$，而单粒子关联 $C_{\mathrm{SF}}(r)/n$ 仅在单六边形跨径 $r = a$ 处因平带相消干涉呈现短程反相负关联（$C_{\mathrm{SF}}(a)/n \approx -0.065$），在 $r \ge 2a$ 及 $r = L/2$ 处干净地衰减为零 [正文图 2(d)]。无论在填充 $n = 2$ [正文图 2(e)，临界耦合外推至有限值 $U_{1,c} \approx 5\times 10^{-3}$] 还是在稀疏填充 $n = 1/18$ [图 S6(b)] 下，配对超流相随尺寸增大均愈发清晰锐利。

> **FIG. S6. 笼目晶格配对超流的热力学极限标度（$t=1$）。** (a) 配对超流相内（$U_1=10^{-3}$，$n=20$，$L=12$ 至 $48$）对 $1/L$ 的热力学极限外推，证实有限长程配对序 $C_{\mathrm{PSF}}(L/2)/n^2 \to 0.28$ 与 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$，同时单粒子相干 $C_{\mathrm{SF}}(L/2)/n \to 0$。(b) 稀疏填充 $n = 1/18$ 下 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 在 $L=12$ 至 $36$ 上的有限尺寸标度。

从对称性视角看，这一零温笼目配对超流精确实现了电荷-$4e$超导背后的序参量结构 [117–119, 129, 136–140, 175, 176]。若将两味玻色子 $\hat a_i, \hat b_i$ 视为占据不同能带、谷或层通道的紧束缚电荷-$2e$ Cooper 对，单玻色子凝聚（$\langle \hat a_i \rangle \neq 0$）对应常规电荷-$2e$超导；而异味复合算符凝聚 $\langle \hat a_i \hat b_i \rangle \neq 0$ 且单粒子序 $\langle \hat a_i \rangle = \langle \hat b_i \rangle = 0$ 则在破缺 $\mathrm{U}(1)_a \times \mathrm{U}(1)_b$ 的同时保留局域 $\mathbb{Z}_2$ 变换 $(\hat a_i, \hat b_i) \mapsto (-\hat a_i, -\hat b_i)$，由此给出标志电荷-$4e$凝聚体的半磁通量子周期性。在电子配对密度波与 $\mathrm{CsV_3Sb_5}$ 环器件等笼目超导平台中 [117, 118, 137, 139, 175, 176]，残余电荷-$4e$配对通常在中间有限温度窗口内寻找，依赖热相位涨落先融化空间配对密度调制而保留四聚体相干。本文的精确基态投影则展示了一种内禀的零温量子干涉机制：阻挫笼目平带的宏观简并在 $T = 0$ 直接阻止了二算符单玻色子的相位锁定，而虚协同跃迁赋予四算符 $ab$ 复合对横跨数千笼目格点的无阻挫相干色散。

### IV.B. 平带六边形坍缩相与吸引单格点坍缩相

当 $U_1$ 增大时，体系通过把所有玻色子凝聚到平带的单个紧致局域本征态上来抑制遍布全晶格的相对密度零点涨落 [30, 113, 114, 135, 173]。绕单个六边形的六个格点（$m = 1, \ldots, 6$），交替振幅态 $|\psi_{\mathrm{hex}}\rangle = \frac{1}{\sqrt{6}} \sum_{m=1}^{6} (-1)^m |m\rangle$ 在每个外部三角形顶点上的近邻跃迁 $(+1 - 1)/\sqrt{6} = 0$ 严格相消 [正文图 2(f)]，并满足 $\hat H_0 |\psi_{\mathrm{hex}}\rangle = -2t |\psi_{\mathrm{hex}}\rangle$。除 $\mathrm{IPR} = \sum_{m=1}^6 (1/6)^2 = 1/6$ 外，我们同时测量归一化近邻密度关联

$$
C_{\mathrm{NN}} = \frac{1}{N_b^2} \sum_{\langle ij \rangle} \langle \hat n_{a,i} \hat n_{a,j} \rangle, \tag{S25}
$$

它在单个六边形上同样取精确几何值 $C_{\mathrm{NN}} = 6(1/6)^2 = 1/6$，而在所有玻色子坍缩至单一格点（$\mathrm{IPR} \to 1$）时趋于零（$C_{\mathrm{NN}} \to 0$）。此外，对六格点六边形作傅里叶变换可给出无自由参数的有限尺寸标度律 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma}, L) = 2\pi^2/(3L^2) \approx 6.58\,L^{-2}$，在 $L = 6$ 至 $36$ 上与 QMC 数据保持三位有效数字的一致。

图 S7(a) 的实空间 QMC 密度关联直观呈现了这一六格点局域结构。在 $U_2 = 0$ 时坍缩之所以严格停留在六个格点，是因为单个六边形构成了平带最小的紧致本征态：若继续压缩到单个格点，动能期望值将从 $-2t N_{\mathrm{tot}}$ 抬升至 $0$，产生高达 $+2t N_{\mathrm{tot}}$ 的广延动能势垒，在任何宏观粒子数下均远超次广延的涨落收益。如图 S7(b) 所示，更紧致的少格点团簇（$C_{\mathrm{NN}} > 1/6$）仅在粒子数极小（$N_b \lesssim 40$，固定填充下随 $L \to \infty$ 消失）时出现，随后在跨越近三个数量级的填充区间内严格锁定在 $C_{\mathrm{NN}} = 1/6$ 六边形平台上。

> **FIG. S7. 笼目晶格六边形坍缩相的实空间结构与六格点平台（$t=1$）。** (a) 六边形坍缩相内（$L=12$，$n=2$，$U_1=10$）的实空间二维密度关联 $\langle \hat n_{a,0}\hat n_{a,\boldsymbol{r}}\rangle$，清晰点亮共享原点 $\boldsymbol{r}=0$ 的紧致六边形。(b) $L=12$ 时近邻关联 $C_{\mathrm{NN}}$ 在 $U_1=1, 10, 100$ 下随填充数 $n$ 的变化，展示小粒子数团簇向跨越近三个密度量级的平坦 $C_{\mathrm{NN}} = 1/6$ 六边形平台（虚线）的收敛。

最后，开启总密度吸引 $U_2 < 0$ 使单格点态相比六格点六边形额外降低 $-\frac{5}{6}|U_2| N_{\mathrm{tot}}^2$ 的相互作用能，一旦 $|U_2| N_{\mathrm{tot}} \gtrsim \frac{12}{5}t$ 即压倒 $+2t N_{\mathrm{tot}}$ 的动能势垒，从而压缩配对超流相区 [图 S8(a)] 并驱动从六边形坍缩（$\mathrm{IPR} = C_{\mathrm{NN}} = 1/6$）到单格点坍缩（$\mathrm{IPR} \to 1, C_{\mathrm{NN}} \to 0$）的急剧相变 [图 S8(b)]。

> **FIG. S8. 总密度吸引作用下从笼目六边形坍缩向单格点坍缩的相变（$t=1$）。** (a) 吸引 $U_2/U_1$ 下 $n=2$（$L=12$）处配对超流相边界 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 的移动。(b) $n=2$（$L=12$）处沿 $U_1 = 0.1$ 的截面，追踪 $\mathrm{IPR}$ 与 $C_{\mathrm{NN}}$ 从六边形坍缩（$1/6$）到单格点坍缩（$\mathrm{IPR} \to 1, C_{\mathrm{NN}} \to 0$）的转变。

---

## V. BPQMC 开启的代表性阻挫量子多体模型

定理 1 的适用范围远超正文式 (4) 的格点双味玻色-哈伯德哈密顿量。在具体展开代表性前沿难题之前，有必要从物理图像上看清固定粒子数 BPQMC 为何能同时突破两道截然不同的高墙——它们此前分别封锁了常规世界线/随机级数展开（SSE）量子蒙特卡洛与有限温巨正则 BAFQMC：

1. *突破局域闭合回路的相位阻挫：* 世界线与 SSE 算法在局域格点基矢下把配分函数拆解为单个玻色子的经典时空轨迹。只要玻色子沿包含奇数条正跃迁键（$t > 0$）、人工磁通（$e^{\mathrm{i}\theta_{ij}}$）、反铁磁交换回路（$J_{\mathrm{ex}} > 0$）或正号四格点环交换（$J_{\mathrm{ring}} > 0$）的闭合回路演化一周，单条轨迹就会携带负号或复相位并引发指数级符号问题。辅助场量子蒙特卡洛则在给定辅助场 $\phi$ 下对所有玻色子轨迹作全局求和，将局域路径权重替换为受反幺正时间反演对称性 $\Theta^2 = +I$ 保护的全局态交叠。
2. *突破巨正则系综的玻色极点发散：* 有限温巨正则 BAFQMC 对所有粒子数 $0, 1, 2, \ldots, \infty$ 求和以得到逆行列式 $[\det(I - \mathcal{B}(\beta,0))]^{-1}$，该几何级数仅在*每一个*辅助场构型 $\phi \in (-\infty, +\infty)$ 下 $\mathcal{B}(\beta,0)$ 的所有本征值均严格位于单位圆内（$\rho(\mathcal{B}) < 1$）时才收敛 [95]。这一约束既把化学势限制在无相互作用能带底之下（$\mu < \varepsilon_{\min}$，无法触及高密度零温物态），又禁止了任何需由无界实辅助场解耦的相互作用通道——因为大场涨落会将 $\mathcal{B}$ 的本征值推过 $1$ 并撞上玻色极点奇点 $\det(I - \mathcal{B}) = 0$。直接在固定粒子数 $N_{\mathrm{tot}}$ 下投影则彻底消除了无穷占据数级数：BPQMC 的构型权重是不含分母极点的有限次多项式 $[P^\dagger \mathcal{B}(2\theta,0)P]^{N_b}$ 或 $\operatorname{per}[P^\dagger \mathcal{B}(2\theta,0)P]$，因此高斯辅助场积分在任意玻色子密度下无条件收敛。

这种无极点收敛性赋予 BPQMC 一套极为简明的无符号相互作用构造法则。设 $\Theta$（$\Theta^2 = +I$）为单体哈密顿量 $\hat H_0$ 的反幺正时间反演对称性。任意厄米单体算符均可按时间反演奇偶分解为 $\Theta$ 奇分量（$\Theta \hat O_- \Theta^{-1} = -\hat O_-$）与 $\Theta$ 偶分量（$\Theta \hat O_+ \Theta^{-1} = +\hat O_+$）。考察由 $\Theta$ 奇算符排斥平方项与 $\Theta$ 偶算符吸引平方项构成的相互作用：

$$
\hat H_{\mathrm{int}} = \sum_{\gamma} \lambda_{-,\gamma} \hat O_{-,\gamma}^2 - \sum_{\eta} \lambda_{+,\eta} \hat O_{+,\eta}^2
    \qquad (\lambda_{-,\gamma} \ge 0,\; \lambda_{+,\eta} \ge 0). \tag{S26}
$$

施行高斯 Hubbard-Stratonovich 变换后，排斥 $\Theta$ 奇平方项解耦为虚切片指数 $\mathrm{i}\sqrt{2\Delta\tau\lambda_{-,\gamma}}\,\phi_{-,\gamma}\hat O_{-,\gamma}$，吸引 $\Theta$ 偶平方项解耦为实切片指数 $\sqrt{2\Delta\tau\lambda_{+,\eta}}\,\phi_{+,\eta}\hat O_{+,\eta}$，其中 $\phi_{\pm} \in (-\infty, +\infty)$ 为实高斯场。由于 $\Theta$ 的反幺正性同时将 $\mathrm{i} \mapsto -\mathrm{i}$ 复共轭并将 $\hat O_{-,\gamma} \mapsto -\hat O_{-,\gamma}$ 翻号，两个负号精确抵消：

$$
\Theta \left(\mathrm{i}\phi_{-,\gamma}\hat O_{-,\gamma}\right) \Theta^{-1} = (-\mathrm{i})\phi_{-,\gamma}(-\hat O_{-,\gamma}) = +\mathrm{i}\phi_{-,\gamma}\hat O_{-,\gamma}, \qquad
    \Theta \left(\phi_{+,\eta}\hat O_{+,\eta}\right) \Theta^{-1} = +\phi_{+,\eta}\hat O_{+,\eta}. \tag{S27}
$$

因此每个虚时切片均与 $\Theta$（$\Theta^2 = +I$）严格对易，在任意粒子数下满足定理 1。

对由 $\Theta = \sigma_x \mathcal{K}$ 交换 $a, b$ 两扇区的双组分（或双层）玻色体系，立刻可得一条极为实用的伙伴双线性恒等式。将 $a$ 扇区上的任意厄米单体算符 $\hat O_a$ 与其在 $b$ 扇区上的时间反演像 $\hat O_b = \Theta \hat O_a \Theta^{-1}$ 配对，其差 $\hat O_a - \hat O_b$ 为 $\Theta$ 奇算符，其和 $\hat O_a + \hat O_b$ 为 $\Theta$ 偶算符。将两项平方相减即可逐项消去同扇区自平方项 $\hat O_a^2$ 与 $\hat O_b^2$：

$$
\frac{g}{4}\left(\hat O_a - \hat O_b\right)^2 - \frac{g}{4}\left(\hat O_a + \hat O_b\right)^2
    = \frac{g}{4}\left(\hat O_a^2 - 2\hat O_a\hat O_b + \hat O_b^2\right) - \frac{g}{4}\left(\hat O_a^2 + 2\hat O_a\hat O_b + \hat O_b^2\right)
    = -\,g\,\hat O_a \hat O_b
    \qquad (g > 0). \tag{S28}
$$

下面展示式 (S26) 与式 (S28) 如何为五类长期备受争议的阻挫量子物态打开第一性原理零温求解大门。

### V.A. 方格环交换模型与二维玻色金属之争

强相互作用玻色子在二维或更高维空间中能否直达绝对零度（$T = 0$）而既不发生玻色-爱因斯坦凝聚、也不冻结为晶态 Mott 绝缘体，转而在缺乏泡利不相容原理的情况下形成可压缩的无能隙“玻色金属”，是量子多体物理中最深刻、最具争议的未解难题之一 [141–144]。受超导薄膜反常金属态、约瑟夫森结阵列与阻挫量子磁体启发 [143, 144]，Paramekanti、Balents 与 Fisher [141] 以及 Motrunich 与 Fisher [142] 提出了二维激子玻色液体（与 $d$ 波玻色液体）理论：四格点方格（plaquette）环交换相互作用在压制单玻色子凝聚的同时，保留了沿动量空间一维延展轮廓（“玻色面”）分布的无能隙集体激发 [图 S9(b)]。尽管无阻挫负号环交换可通过世界线与 SSE QMC 模拟 [177, 178]，准一维梯子也在 DMRG 中证实支持自旋-玻色金属态 [179]，但二维变分计算表明其与配对凝聚或晶态价键序存在激烈竞争 [180]，使二维玻色金属在真正热力学极限下的命运长期争论不休。要终结这一争议，必须在各向同性的大尺寸二维 $L \times L$ 晶格上开展无偏基态计算；然而阻挫正号方格环交换（$J_{\mathrm{ring}} > 0$）在世界线与 SSE QMC 中带来严重符号问题 [53, 54]，无能隙玻色面违背面积律纠缠（$S_{\mathrm{ent}} \propto L\ln L$）令二维张量网络难以企及 [36, 39]，而实辅助场键解耦在巨正则 BAFQMC 中又会撞上玻色极点而发散 [95]。

> **FIG. S9. 方格环交换过程与二维玻色金属动量空间玻色面。** (a) 基本正方晶格方格 $\square = (1,2,3,4)$，位于角点 $(2,3)$ 的异味玻色子以阻挫正振幅 $+J_{\mathrm{ring}} > 0$ 沿方格协同跃迁至角点 $(1,4)$，通过对边 $(12)$ 与 $(34)$（阴影粗边）上的伙伴键算符解耦。(b) 第一布里渊区 $(k_x a, k_y a)$ 中激子玻色液体的无能隙 $d$ 波玻色面直线 $k_x = 0$ 与 $k_y = 0$（红线）。

BPQMC 一举打破了这一僵局。考察图 S9(a) 所示的双味正方晶格环交换哈密顿量：

$$
\hat H_{\mathrm{ring}}
    = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right)
    + J_{\mathrm{ring}} \sum_{\square} \left(\hat a_1^\dagger \hat b_4^\dagger \hat a_2 \hat b_3 + \hat a_3^\dagger \hat b_2^\dagger \hat a_4 \hat b_1 + \mathrm{h.c.}\right)
    - J_{\mathrm{ring}} \sum_{\square} \sum_{e \subset \square} \left(\hat a_{e_1}^\dagger \hat b_{e_1}^\dagger \hat a_{e_2} \hat b_{e_2} + \mathrm{h.c.}\right), \tag{S29}
$$

并可任意叠加正文式 (4) 的格点密度相互作用。在每条键 $(ij)$ 上定义两味（$\sigma \in \{a,b\}$）的厄米键跃迁算符与键流算符：

$$
\hat K_{\sigma,ij} = \hat\psi_{\sigma,i}^\dagger \hat\psi_{\sigma,j} + \hat\psi_{\sigma,j}^\dagger \hat\psi_{\sigma,i}, \qquad
    \hat J_{\sigma,ij} = \mathrm{i}\left(\hat\psi_{\sigma,i}^\dagger \hat\psi_{\sigma,j} - \hat\psi_{\sigma,j}^\dagger \hat\psi_{\sigma,i}\right), \tag{S30}
$$

它们在 $\Theta = \sigma_x \mathcal{K}$ 下满足 $\Theta \hat K_{a,ij}\Theta^{-1} = +\hat K_{b,ij}$ 与 $\Theta \hat J_{a,ij}\Theta^{-1} = -\hat J_{b,ij}$。在方格对边 $(12)$ 与 $(34)$ 上，将 $\hat O_a^{(1)} = \hat J_{a,12} + \hat J_{a,34}$ 与 $\hat O_b^{(1)} = -\hat J_{b,12} - \hat J_{b,34}$ 配对，并将 $\hat O_a^{(2)} = \hat K_{a,12} - \hat K_{a,34}$ 与 $\hat O_b^{(2)} = \hat K_{b,12} - \hat K_{b,34}$ 配对，代入式 (S28)（取 $g = J_{\mathrm{ring}}/2 > 0$）即可将每个方格项精确表为两项 $\Theta$ 奇排斥平方减去两项 $\Theta$ 偶吸引平方：

$$
\begin{aligned}
    \hat H_{\square}^{(12,34)} ={}& \frac{J_{\mathrm{ring}}}{8}\Bigl[\bigl(\hat J_{a,12}+\hat J_{a,34}+\hat J_{b,12}+\hat J_{b,34}\bigr)^2 + \bigl(\hat K_{a,12}-\hat K_{a,34}-\hat K_{b,12}+\hat K_{b,34}\bigr)^2\Bigr] \\
    &- \frac{J_{\mathrm{ring}}}{8}\Bigl[\bigl(\hat J_{a,12}+\hat J_{a,34}-\hat J_{b,12}-\hat J_{b,34}\bigr)^2 + \bigl(\hat K_{a,12}-\hat K_{a,34}+\hat K_{b,12}-\hat K_{b,34}\bigr)^2\Bigr] \\
    ={}& J_{\mathrm{ring}}\left(\hat a_1^\dagger \hat b_4^\dagger \hat a_2 \hat b_3 + \hat a_3^\dagger \hat b_2^\dagger \hat a_4 \hat b_1 + \mathrm{h.c.}\right)
    - J_{\mathrm{ring}} \sum_{e \in \{(12),(34)\}} \left(\hat a_{e_1}^\dagger \hat b_{e_1}^\dagger \hat a_{e_2} \hat b_{e_2} + \mathrm{h.c.}\right).
\end{aligned} \tag{S31}
$$

加上旋转 $90^\circ$ 的对边项 $\hat H_{\square}^{(23,41)}$ 即恢复完整的正方晶格四重对称性，同时保持每个辅助场切片在 $\Theta = \sigma_x \mathcal{K}$（$\Theta^2 = +I$）下严格不变，使二维环交换玻色金属候选体系化为可扩展的无符号基态模拟。

### V.B. 对称性保护玻色整数量子霍尔物态与自旋轨道耦合拓扑相变

在电子体系中，单粒子能带拓扑即可直接给出整数量子霍尔平台；而无相互作用玻色子只会平凡地凝聚到最低单粒子态，若要稳定玻色整数量子霍尔物态——即无需内禀分数化准粒子即可呈现量子化霍尔电导 $\sigma_{xy} = 2$ 及反向传播电荷与中性边缘流的标志性相互作用对称性保护拓扑态 [145–147, 181–184]——则必须依靠强相互作用与磁通的协同作用 [图 S10(b)]。密切相关的规范阻挫区间正在光学磁通晶格、激光辅助 Hofstadter/Haldane 光学晶格以及二维或三维拉曼自旋轨道耦合量子气体中展开活跃探索 [22, 23, 25, 29, 149, 155, 156, 185–187]，其中超流、条纹超固相与拓扑霍尔绝缘体之间的体态量子相变性质备受关注。然而现有大规模数值方法在此均受掣肘：复 Peierls 相位 $e^{\pm\mathrm{i}\theta_{ij}}$ 为闭合世界线回路赋予振荡的 Aharonov-Bohm 相位并摧毁局域基矢 QMC；窄柱面 DMRG 在二维体态霍尔平台相变附近受限于强烈的长宽比有限尺寸效应 [183, 184]；巨正则 BAFQMC 则被锁在单粒子能带底之下（$\mu < \varepsilon_{\min}$）[95]，无法进入零温不可压缩拓扑平台所需的整数高密度填充（每组分 $\nu = 1$）。

> **FIG. S10. 时间反演对称反通量晶格与玻色整数量子霍尔边缘结构。** (a) 感受相反人工磁通 $+\Phi$ 与 $-\Phi$（$t_{ij}e^{\pm\mathrm{i}\theta_{ij}}$）并由跨组分拉曼自旋翻转隧穿 $w_{ij}$ 耦合的双组分玻色晶格。(b) 在整数晶格填充（每组分 $\nu = 1$）下，强相互作用稳定出量子化霍尔电导 $\sigma_{xy}=2$ 的拓扑体态，承载反向传播的下游电荷边缘模（$\hat\rho_a + \hat\rho_b$，蓝色实线）与上游中性边缘模（$\hat\rho_a - \hat\rho_b$，红色虚线）。

在 BPQMC 中，考察同时包含相反人工磁通与对称拉曼自旋翻转隧穿的双组分玻色体系 [图 S10(a)]：

$$
\hat H_{\mathrm{SOC}}
    = \sum_{i,j} t_{ij}\left(e^{+\mathrm{i}\theta_{ij}} \hat a_i^\dagger \hat a_j + e^{-\mathrm{i}\theta_{ij}} \hat b_i^\dagger \hat b_j\right)
    + \sum_{i,j} \left(w_{ij} \hat a_i^\dagger \hat b_j + w_{ij}^* \hat b_i^\dagger \hat a_j\right), \tag{S32}
$$

其中 $t_{ij} = t_{ji}$ 为实对称跃迁，$\theta_{ij} = -\theta_{ji}$ 为任意晶格规范相位（如反通量 Hofstadter 磁通或 Haldane 环路相位），$w_{ij} = w_{ji} \in \mathbb{C}$ 为复对称自旋翻转隧穿振幅。在 $\Theta = \sigma_x \mathcal{K}$ 作用下，两味交换与复共轭将 $e^{+\mathrm{i}\theta_{ij}}\hat a_i^\dagger \hat a_j \leftrightarrow e^{-\mathrm{i}\theta_{ij}}\hat b_i^\dagger \hat b_j$ 互换，并将 $w_{ij}\hat a_i^\dagger \hat b_j \mapsto w_{ij}^*\hat b_i^\dagger \hat a_j = w_{ji}^*\hat b_i^\dagger \hat a_j$ 映回自身，使 $\hat H_{\mathrm{SOC}}$ 严格保持 $\Theta$ 不变（$\Theta^2 = +I$）。与任意形如式 (S26) 的相互作用耦合后，BPQMC 可在大尺寸二维环面上直接锁定每组分 $\nu = 1$ 的精确整数填充并以 $O(N_\tau N^2)$ 复杂度投影至基态，为玻色量子霍尔体相变、反向传播边缘关联及自旋轨道耦合超固相临界性提供第一性原理工具 [25, 146, 155, 156, 184, 186]。

### V.C. 长程偶极原子双层与莫尔激子凝聚体

两场实验革命——涵盖亚 50 纳米层间距镝原子双层、铒原子光学晶格固体与极性分子玻色-爱因斯坦凝聚体的超冷偶极量子模拟器 [26, 32, 128, 158, 159, 188, 189]，以及实现强关联层间激子凝聚体与偶极激子绝缘体的半导体及过渡金属硫族化合物莫尔双层 [154, 160, 190–196]——将长程相互作用玻色双层推上了凝聚态与原子分子物理的最前沿。两大领域共同面临一个核心争议：在零温下，阻挫三角、蜂窝或莫尔晶格几何如何与层内 $1/r^3$（或屏蔽库仑）排斥及强层间吸引相互交织，进而主导偶极 Wigner 晶体、配对超流、兼具晶格序与层间相干的配对超固相以及多层自束缚量子液滴之间的竞争路径 [158, 160, 189, 196, 197]。平均场 Gross-Pitaevskii 理论无法捕捉无单粒子凝聚的配对序与强晶格量子涨落，阻挫莫尔或三角跃迁（$t > 0$ 或谷磁通跃迁）阻断了蠕虫与世界线 QMC [45, 49, 51]，而长程相互作用诱发的稠密远距纠缠亦严重限制了二维张量网络。

> **FIG. S11. 长程偶极与莫尔激子双层几何示意。** 层间距为亚波长尺度 $d$、偶极矩垂直平面同向极化（或承载层间激子偶极）的两层平行二维晶格，兼具层内并排排斥 $+V_{\mathrm{intra}}(r) > 0$ 与跨层首尾相吸 $-V_{\mathrm{inter}}(r) < 0$。

直接从图 S11 所示的实验微观双层哈密顿量出发，

$$
\hat H_{\mathrm{bilayer}}
    = t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right)
    + \frac{1}{2}\sum_{i,j} V_{\mathrm{intra},ij}\left(\hat n_{a,i}\hat n_{a,j} + \hat n_{b,i}\hat n_{b,j}\right)
    - \sum_{i,j} V_{\mathrm{inter},ij}\,\hat n_{a,i}\hat n_{b,j}, \tag{S33}
$$

将两层密度改写为相对密度（$\hat n_{a,i} - \hat n_{b,i}$）与总密度（$\hat n_{a,i} + \hat n_{b,i}$）通道，即可把相互作用恒等变换为

$$
\hat H_{\mathrm{LR}}
    = \frac{1}{2}\sum_{i,j} V^{(-)}_{ij}\left(\hat n_{a,i} - \hat n_{b,i}\right)\left(\hat n_{a,j} - \hat n_{b,j}\right)
    - \frac{1}{2}\sum_{i,j} V^{(+)}_{ij}\left(\hat n_{a,i} + \hat n_{b,i}\right)\left(\hat n_{a,j} + \hat n_{b,j}\right), \tag{S34}
$$

其中 $V^{(-)}_{ij} = \frac{1}{2}(V_{\mathrm{inter},ij} + V_{\mathrm{intra},ij})$，$V^{(+)}_{ij} = \frac{1}{2}(V_{\mathrm{inter},ij} - V_{\mathrm{intra},ij})$。只要布里渊区内傅里叶分量满足 $V^{(-)}(\boldsymbol{q}) \ge 0$ 与 $V^{(+)}(\boldsymbol{q}) \ge 0$——包括亚波长间距偶极光学晶格双层（$d \ll a_{\mathrm{lat}}$，在 Feshbach 谐振调控局域接触作用配合下，首尾跨层吸引 $V_{\mathrm{inter},ii} \propto 2/d^3$ 远强于层内近邻排斥 $V_{\mathrm{intra},\langle ij\rangle} \propto 1/a_{\mathrm{lat}}^3$，从而满足 $V_{\mathrm{inter}}(\boldsymbol{q}) \ge V_{\mathrm{intra}}(\boldsymbol{q}) \ge 0$）[128, 158, 197]——在动量空间对角化相互作用核即可将式 (S34) 直接归入无符号锥式 (S26)，适用于任意阻挫晶格与任意层填充密度。

### V.D. 关联配对跃迁与阻挫反铁磁赝自旋 XY 磁体

光学晶格双组分超冷玻色子、极性分子阵列与里德堡偶极模拟器天然实现了可调谐赝自旋超交换与关联配对隧穿 [115, 116, 188, 198–203]。当这类双组分玻色子占据非二分的三角或笼目晶格时，非对角反铁磁赝自旋 XY 交换 $+J_{\mathrm{ex}}(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+)$（$\hat S_i^+ \equiv \hat a_i^\dagger \hat b_i$，$J_{\mathrm{ex}} > 0$）与相干键配对协同跃迁 $-J_{\mathrm{pair}}(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.})$ 展开直接竞争 [图 S12]。在这一赝自旋与超流耦合的阻挫舞台上，几何阻挫究竟能否稳定出 $120^\circ$ 矢量手性序、残余手性自旋液体、晶格超固相或非常规连续超流-配对超流量子相变，数十年来受到深入研究 [4–6, 9, 200, 203]；然而反铁磁 XY 交换 $J_{\mathrm{ex}} > 0$ 在每个三格点三角回路上都违背 Marshall 符号法则［$(-J_{\mathrm{ex}})^3 < 0$］[53, 54, 204]，在世界线与 SSE QMC 中立即引发符号问题。

> **FIG. S12. 非二分三角晶格上的关联非对角键相互作用。** (a) 驱动局域 $ab$ 对整体跨键移动的相干键配对协同跃迁 $-J_{\mathrm{pair}}(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.})$。(b) 使三格点闭合回路受挫的反铁磁跨味赝自旋 XY 交换 $+J_{\mathrm{ex}}(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+)$（$J_{\mathrm{ex}} > 0$）。

利用式 (S30) 的键跃迁算符 $\hat K_{\sigma,ij}$（$\Theta \hat K_{a,ij}\Theta^{-1} = +\hat K_{b,ij}$）与键流算符 $\hat J_{\sigma,ij}$（$\Theta \hat J_{a,ij}\Theta^{-1} = -\hat J_{b,ij}$），伙伴恒等式 (S28) 保证 $+g\,\hat J_{a,ij}\hat J_{b,ij}$（$g \ge 0$）与 $-g'\,\hat K_{a,ij}\hat K_{b,ij}$（$g' \ge 0$）各自独立无符号问题：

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

取 $g = g' = J_{\mathrm{pair}}/2 > 0$ 给出纯键配对协同跃迁 $-J_{\mathrm{pair}}(\hat a_i^\dagger \hat b_i^\dagger \hat a_j \hat b_j + \mathrm{h.c.})$；取 $g > g' \ge 0$（例如 $g = J_{\mathrm{ex}} > 0, g' = 0$）则在任意三角、笼目或三维非二分晶格上实现伴随无阻挫配对跃迁的阻挫反铁磁赝自旋 XY 交换 $+J_{\mathrm{ex}}(\hat S_i^+ \hat S_j^- + \hat S_i^- \hat S_j^+)$，还可与式 (S34) 中的反铁磁 Ising 相对密度排斥 $+J_z (\hat n_{a,i}-\hat n_{b,i})(\hat n_{a,j}-\hat n_{b,j})$（$J_z \ge 0$）自由组合。

### V.E. 三维阻挫烧绿石与超笼目平带玻色物态

将几何平带阻挫从二维拓展至三维空间——进入共顶点四面体构成的烧绿石（pyrochlore）晶格（$N = 4L^3$）与共顶点三角形构成的超笼目（hyperkagome）晶格（$N = 12L^3$）——直指现代多体计算物理最突出的盲区之一 [113, 153, 205–211]。尽管烧绿石晶格上的无阻挫玻色跃迁或无阻挫量子自旋冰区间可通过世界线与 SSE QMC 模拟 [212, 213]，但近期角分辨光电子能谱在 $\mathrm{CaNi_2}$ 与 $\mathrm{CuV_2S_4}$ 中相继发现三维烧绿石平带所聚焦的阻挫正跃迁区间 $t > 0$ [157, 173, 214, 215]，却令所有传统无偏方法束手无策。在 $t > 0$ 下，三维四面体网络上的相消干涉将最低单玻色子能带在整个三维布里渊区内压平，支撑起围绕六格点环路的紧致局域本征态，其向外跃迁在平面内顶点与平面外三维四面体顶角上同时精确相消 [图 S13]。在三维空间中，量子涨落与虚配对协同跃迁究竟能否稳定出三维平带配对超流、触发受动能阻挫锁定的六格点四面体环坍缩，抑或孕育非常规的三维平带量子临界现象，迄今几乎是一片无偏数值空白：三维面积律纠缠按 $S_{\mathrm{ent}} \propto L^2$ 增长（迫使张量网络键维数按 $e^{c L^2}$ 指数发散），精确对角化仅能触及单个 $2\times 2\times 2$ 烧绿石超胞（$32$ 个格点），而世界线与 SSE QMC 在每个四面体的每个三角形面上都会遭遇符号问题。

> **FIG. S13. 三维烧绿石晶格平带阻挫与紧致局域六边形环。** 三维烧绿石晶格（$t > 0$）中六个上下交替排布的共顶点正四面体围绕一个振幅按 $(+,-,+,-,+,-)$ 交替的六格点平带本征态（$\varepsilon_{\mathrm{flat}} = -2t$），其向外跃迁振幅在所有共享的平面内顶点与三维平面外四面体顶角（空心圆）上均严格相消 $(+1)+(-1)=0$。

由于定理 1 在任意空间维度下成立，且凝聚态闭合性完全不受纠缠截面限制，BPQMC 能够以与二维同等简洁的方式模拟三维烧绿石与超笼目晶格：在稀疏近邻跃迁下沿 $N = 4L^3$ 个格点推进单粒子轨道矢量，每次扫描仅需 $O(N_\tau N)$ 次运算。线性尺寸 $L = 10$ 至 $16$（$N = 4000$ 至 $16\,384$ 个三维阻挫烧绿石格点）的体系由此直接纳入无符号基态投影的射程，开启了三维阻挫玻色物质的全新探索疆域。
