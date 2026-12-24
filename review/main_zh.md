# 无符号问题的玻色子投影量子蒙特卡洛

*与 [`main.tex`](../main.tex) 同步的 KaTeX 中文审阅镜像。可高亮任意语句或公式以添加批注；规范修改将合入 `main.tex`，编译至 `pdf/main.pdf`，并通过 `scripts/sync-review.py` 刷新（参见 [`review/README.md`](README.md)）。*

**作者：** Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li

**基线：** initial — 干净基线 — 零差异高亮。

---

## 审阅导览

- 摘要
- 引言
- 定粒子数矢量投影
- 时间反演对称性判据
- 阻挫双味 Bose-Hubbard 模型
- 三角晶格液滴标度律
- Kagome 平带塌缩与配对超流性
- 总结与展望
- 致谢
- 数据可用性
- 代码可用性

---

## 摘要

强相互作用阻挫玻色子的无偏零温模拟一直是量子多体物理中的核心难题：几何阻挫会在局域世界线算法中引发严重的符号问题，而一般玻色波函数的交叠则涉及计算上难以处理的矩阵积和式（permanent）。本文提出了一种固定粒子数下的无符号问题玻色子投影量子蒙特卡洛框架，其核心在于采用在单体虚时演化下保持代数封闭的乘积试探凝聚态。这一代数封闭性将多玻色子交叠、等时关联函数以及局域更新完全归约到 $N$ 分量单粒子矢量运算，每次扫描的计算复杂度仅为 $O(N_{\tau} N^{2})$，从而彻底消除了矩阵求逆与化学势限制。我们严格证明，满足 $\Theta^{2}=+I$ 的反幺正时间反演对称性能够确保两类试探波函数具有严格非负的构型权重：一类是偶数玻色子数下的单轨道试探态，另一类是任意粒子数下的一般双轨道玻色积和式。对阻挫双味 Bose-Hubbard 模型的大规模数值模拟揭示了三角晶格上服从普适 $N_{\mathrm{tot}}^{1/6}$ 尺寸标度的可压缩自束缚超流液滴，以及 kagome 晶格上平带六角塌缩与配对超流性之间的竞争。

---

## 引言

几何阻挫与强相互作用共同孕育了丰富多彩的零温玻色量子相，涵盖超固体、自束缚量子液滴、手性超流体、分数量子霍尔液体以及量子自旋液体等 [1–16]。近年来，超冷原子、偶极气体和里德堡原子阵列等实验平台的突破已能够在单格点分辨与操控下直接实现这些阻挫 Bose-Hubbard 模型 [17–32]。然而，在大尺度二维晶格上无偏地获取其基态性质依然面临严峻挑战。张量网络与变分波函数方法在准一维圆柱几何及特定变分流形上取得了极高精度 [33–44]，而可扩展的世界线与随机级数展开量子蒙特卡洛（QMC）方法 [45–51] 则依赖局域哈密顿量矩阵元构建统计权重。当跃迁振幅在闭合回路上形成阻挫时，相消干涉会诱发负权重并导致指数级符号问题 [52–60]，使得无符号问题的局域表象方案仅局限于少数特殊二聚体与自旋几何结构 [61–65]。

辅助场 QMC 以 Hubbard-Stratonovich（HS）解耦后单体演化算符的全局迹取代局域矩阵元权重 [66–73]。在费米子体系中，全局反幺正对称性与代数正定结构保护了大类强关联及阻挫模型中的权重非负性 [74–91]，同时发展出积分围道变形与基矢旋转等缓解策略 [92–95]。将对称性保护的辅助场 QMC 推广至有限温玻色子虽然为绕开几何阻挫提供了全局路径 [96, 97]，但巨正则系综的玻色迹要求化学势严格低于单粒子能带底方能收敛，且每次虚时扫描均需承受立方标度的矩阵求逆开销 [96, 98–100]。固定粒子数下的基态投影 QMC 天然避免了化学势限制，因为有限 $N_b$ 下的态交叠表现为单粒子振幅的多项式 [101–106]。尽管如此，一般多玻色子态交叠仍需计算复杂度呈指数增长的矩阵积和式 [107]，且此前尚无普适对称性原理能够保证玻色投影模拟的权重非负性。

在本快报中，我们建立了基于乘积试探凝聚态的无符号问题玻色子投影 QMC（BPQMC）框架。由于单轨道凝聚态在单体高斯演化算符作用下保持代数封闭，构型交叠、格林函数以及局域 Metropolis 更新均简化为 $N$ 分量矢量操作，使单次扫描复杂度降至 $O(N_{\tau} N^{2})$ 并彻底免除矩阵求逆。我们证明了满足 $\Theta^{2}=+I$ 的反幺正时间反演对称性（TRS）可保证偶数玻色子数单轨道试探态与任意粒子数一般双轨道玻色积和式的权重非负性，从而揭示出玻色积和式与费米子 Kramers 行列式之间的深刻代数差异。将 BPQMC 应用于三角晶格与 kagome 晶格上的阻挫双味 Bose-Hubbard 模型，我们发现了服从普适 $N_{\mathrm{tot}}^{1/6}$ Bogoliubov 尺寸标度的可压缩自束缚超流液滴 [11, 108–113]，以及与类 $4e$ 电荷配对超流性 [116–120] 相互竞争的平带六角塌缩相 [114, 115]。

---

## 定粒子数矢量投影

只要试探波函数 $|\Phi_T\rangle$ 在固定粒子数子空间内与真实基态具有非零交叠，投影 QMC 即可通过 $\langle \hat O \rangle = \lim_{\theta\to\infty} \langle \Phi_T | e^{-\theta\hat H}\hat O e^{-\theta\hat H} | \Phi_T \rangle / \langle \Phi_T | e^{-2\theta\hat H} | \Phi_T \rangle$ 提取任意物理观测量 $\hat O$ 的基态期望值。考虑相互作用玻色哈密顿量 $\hat H = \hat H_0 + \sum_\gamma g_\gamma \hat O_\gamma^2$，其中 $\hat H_0$ 为二次型部分，$\hat O_\gamma$ 为厄米单体算符。将总投影长度 $2\theta = N_\tau \Delta\tau$ 离散为 $N_\tau$ 个虚时切片，并对每一四次方相互作用道施行实高斯 HS 积分分解 [66, 67]，即 $e^{-\Delta\tau g_\gamma \hat O_\gamma^2} = \int (2\pi)^{-1/2}\mathrm{d}\phi\, e^{-\phi^2/2 + \alpha_\gamma \phi \hat O_\gamma}$（其中排斥道 $g_\gamma > 0$ 取 $\alpha_\gamma = \mathrm{i}\sqrt{2\Delta\tau g_\gamma}$，吸引道 $g_\gamma < 0$ 取 $\alpha_\gamma = \sqrt{-2\Delta\tau g_\gamma}$），可将配分交叠表示为在高斯先验权重 $P_{\mathrm{HS}}(\phi) = \prod_\ell (2\pi)^{-1/2} e^{-\phi_\ell^2/2}$ 与单体演化算符 $\hat U(\tau_2,\tau_1)$ 下的泛函积分 $\int \mathcal{D}\phi\, P_{\mathrm{HS}}(\phi) \langle \Phi_T | \hat U(2\theta,0) | \Phi_T \rangle$。

对于占据同一归一化轨道 $P \in \mathbb{C}^{N}$ 的 $N$ 个玻色模式 $\hat{\boldsymbol{a}}^\dagger = (\hat a_1^\dagger, \ldots, \hat a_N^\dagger)$，定义 $N_b$ 粒子试探凝聚态 $|\Phi_T^{(1)}(P)\rangle = (N_b!)^{-1/2} (\hat{\boldsymbol{a}}^\dagger P)^{N_b} |0\rangle$。将产生算符逐一跨过单体高斯算符对易，即可得到精确的代数封闭关系 $e^{-\hat{\boldsymbol{a}}^\dagger T \hat{\boldsymbol{a}}} |\Phi_T^{(1)}(P)\rangle = |\Phi_T^{(1)}(e^{-T}P)\rangle$，且两个轨道分别为 $P_L$ 与 $P_R$ 的此类试探态交叠为 $(P_L^\dagger P_R)^{N_b}$ [121]。记各时间片单粒子演化矩阵之乘积为 $\mathcal{B}(\tau_2,\tau_1) = \prod_\ell e^{-h_\ell(\phi_\ell)}$，并定义演化矢量 $P_R(\tau) = \mathcal{B}(\tau,0)P$ 与 $P_L^\dagger(\tau) = P^\dagger \mathcal{B}(2\theta,\tau)$，则完整的多体构型交叠直接塌缩为单个内积的幂次：

$$
\langle \Phi_T^{(1)}(P) | \hat U(2\theta,0) | \Phi_T^{(1)}(P) \rangle
    = \left[ P^\dagger \mathcal{B}(2\theta,0) P \right]^{N_b}. \tag{1}
$$

对式 (1) 进行源场求导，即得固定辅助场构型 $\phi$ 下的纯外积形式等时格林函数 $\overline{G}_{ij}(\tau) \equiv \langle \hat a_j^\dagger \hat a_i \rangle_\phi$：

$$
\overline{G}_{ij}(\tau) = N_b \frac{[P_R(\tau)]_i [P_L^\dagger(\tau)]_j}{P_L^\dagger(\tau) P_R(\tau)}. \tag{2}
$$

当某一局域格点对角矩阵元发生 $\Delta_i = e^{-(h_i'-h_i)}-1$ 的更新时，单粒子交叠仅乘以因子 $r_b = 1 + \Delta_i \overline{G}_{ii}(\tau)/N_b$，由此仅需 $O(1)$ 标量运算即可给出构型权重比 $r_b^{N_b}$；配合每个时间片 $O(N^2)$（对稀疏晶格跃迁则为 $O(N)$）的矩阵-矢量乘法，整次扫描复杂度仅为 $O(N_\tau N^2)$ 且全程无需矩阵求逆。对 $P_R(\tau)$ 与 $P_L^\dagger(\tau)$ 定期执行 $L_2$ 归一化在式 (2) 中严格相消，从而彻底消除数值溢出；同时，所有正规序 $n$ 体观测量均可由式 (2) 附带精确阶乘前置因子直接计算 [121]。

对于粒子数相等（$N_a = N_b$）的双味玻色系统 $\hat{\boldsymbol{a}}$ 与 $\hat{\boldsymbol{b}}$，将共轭轨道配对可构造因子化试探态

$$
|\Phi_T^{(2)}(P)\rangle
    = \frac{1}{N_b!} \left(\hat{\boldsymbol{a}}^\dagger P\right)^{N_b}
      \left(\hat{\boldsymbol{b}}^\dagger P^*\right)^{N_b} |0\rangle. \tag{3}
$$

只要解耦后的单体演化矩阵满足 $\mathcal{B}_b = \mathcal{B}_a^*$，构型权重便直接化简为 $W(\phi) = P_{\mathrm{HS}}(\phi) |P^\dagger \mathcal{B}_a(2\theta,0) P|^{2N_b} \ge 0$，且每次局域场更新均由 $|r_b|^{2N_b}$ 控制。

---

## 时间反演对称性判据

更一般地，考虑在任意保持 $\Theta$ 不变性的单体切片矩阵 $h_\ell(\phi_\ell)$ 作用下演化的 $N_{\mathrm{m}}$ 个玻色模式 $\hat{\boldsymbol{\psi}}^\dagger$，其中允许存在多轨道或跨味耦合。此处 $\Theta = U \mathcal{K}$ 为单粒子空间中的反幺正时间反演算符，由幺正矩阵 $U$ 与复共轭算符 $\mathcal{K}$ 复合而成，且 $\Theta^2 = U U^* = +I$ 这一类对称性要求矩阵 $U$ 满足对称条件 $U^{\mathsf{T}} = U$。

> **Theorem 1 (无符号问题判据).** *假设每一 HS 解耦时间片矩阵 $h_\ell(\phi_\ell)$ 均保持满足 $\Theta^2 = +I$ 的反幺正时间反演对称性 $\Theta = U\mathcal{K}$。则以下两类试探态均给出实且非负的构型权重 $W(\phi) \ge 0$：其一为偶数玻色子数 $N_b$ 下满足 $P = \Theta P$ 的单轨道试探态 $|\Phi_T^{(1)}(P)\rangle$；其二为任意 $N_b \ge 1$ 下的双轨道试探态 $|\Phi_T^{(2)}(P, \Theta P)\rangle \propto (\hat{\boldsymbol{\psi}}^\dagger P)^{N_b} (\hat{\boldsymbol{\psi}}^\dagger \Theta P)^{N_b} |0\rangle$。*

共同对称性要求完整单粒子演化矩阵 $\mathcal{B} = \mathcal{B}(2\theta,0)$ 满足 $U^{-1}\mathcal{B}^* U = \mathcal{B}$。在单轨道情形中，结合 $P = U P^*$ 与 $U^{\mathsf{T}} = U$ 可得 $(P^\dagger \mathcal{B} P)^* = P^{\mathsf{T}} \mathcal{B}^* P^* = P^\dagger U \mathcal{B}^* U^\dagger P = P^\dagger \mathcal{B} P \in \mathbb{R}$，因而偶数幂次 $N_b$ 必然保证 $[P^\dagger \mathcal{B} P]^{N_b} \ge 0$。对于双轨道试探态 $|\Phi_T^{(2)}\rangle \equiv |\Phi_T^{(2)}(P,\Theta P)\rangle$，定义 $\alpha = P^\dagger \mathcal{B} P$ 与 $\beta = P^\dagger \mathcal{B}(\Theta P)$，则 $\Theta^2 = +I$ 严格给出 $(\Theta P)^\dagger \mathcal{B}(\Theta P) = \alpha^*$ 与 $(\Theta P)^\dagger \mathcal{B} P = \beta^*$。按跨轨道配对数 $k$ 对全部 $(2N_b)!$ 项玻色 Fock 收缩求和，可将对应的 $2N_b \times 2N_b$ 矩阵积和式显式地化归为平方和形式 [121]：

$$
\langle \Phi_T^{(2)} | \hat U(2\theta,0) | \Phi_T^{(2)} \rangle
    \propto \sum_{k=0}^{N_b} \binom{N_b}{k}^2 |\alpha|^{2(N_b-k)} |\beta|^{2k} \ge 0. \tag{4}
$$

当跨味跃迁消失、$\Theta$ 交换双味（$U=\sigma_x$）且 $P$ 仅支承于第一味空间时，$\beta = 0$，式 (4) 直接退化为式 (3) 的因子化权重形式（完整推导以及与费米子行列式对比的不同对称类讨论见补充材料第 III 节 [121]）。

---

## 阻挫双味 Bose-Hubbard 模型

为研究各向同性二维晶格上强相互作用阻挫玻色子的基态相图，我们考察如下双味 Bose-Hubbard 哈密顿量：

$$
\begin{aligned}
    \hat H ={}& t \sum_{\langle ij \rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) \\
    &+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
    + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2,
\end{aligned} \tag{5}
$$

其中 $t > 0$ 为阻挫最近邻跃迁振幅，$\hat n_{a,i} = \hat a_i^\dagger \hat a_i$ 与 $\hat n_{b,i} = \hat b_i^\dagger \hat b_i$ 为局域粒子数算符，双味粒子数保持平衡 $N_a = N_b$，总填充数为 $n = N_{\mathrm{tot}}/N$（$N_{\mathrm{tot}} = 2N_b$）。相互作用项中 $U_1 \ge 0$ 抑制局域味不平衡，$U_2 \le 0$ 则引入吸引性的总密度相互作用。经由 HS 变换，$U_1$ 项解耦为互为相反数的虚部在位势 $\pm \mathrm{i}\sqrt{2\Delta\tau U_1}\,\phi_{1,i\ell}\hat n_{a/b,i}$，而 $U_2$ 项解耦为双味共享的实部在位势 $\sqrt{-2\Delta\tau U_2}\,\phi_{2,i\ell}(\hat n_{a,i}+\hat n_{b,i})$。两类解耦通道均保持味交换时间反演对称性 $\Theta = \sigma_x \mathcal{K}$（$\Theta^2 = +I$），由定理 1 保证了整个 $(U_1 \ge 0, U_2 \le 0, n)$ 参数空间内权重严格非负。在三角晶格与 kagome 晶格小团簇上针对 $U_1 > 0$ 与 $U_2 < 0$ 开展的固定粒子数扇区精确对角化（ED）定量基准检验表明，两者在统计误差范围内完全一致（补充材料图 S1 [121]）。

为刻画空间局域化、超流序以及对凝聚行为，我们测量了逆参与率 $\mathrm{IPR} = N_b^{-2}\sum_i \langle \hat n_{a,i}^2 \rangle$（由此定义有效空间尺度 $\xi = \mathrm{IPR}^{-1/2}$、内部有效密度 $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$ 以及扣除散粒噪声的估计量 $\overline{\mathrm{IPR}}$ [121]）、单粒子与配对超流结构因子 $S_{\mathrm{SF}}(\boldsymbol{k})$ 和 $S_{\mathrm{PSF}}(\boldsymbol{k}) = N^{-2}\sum_{ij} e^{\mathrm{i}\boldsymbol{k}\cdot(\boldsymbol{r}_i-\boldsymbol{r}_j)} \langle \hat a_i^\dagger \hat b_i^\dagger \hat b_j \hat a_j \rangle$，以及关联长度比 $R_{\mathcal{O}}(\boldsymbol{k}) = 1 - S_{\mathcal{O}}(\boldsymbol{k}+\delta\boldsymbol{k})/S_{\mathcal{O}}(\boldsymbol{k})$。

> **FIG. 1. 三角晶格相图与可压缩液滴标度律（$t=1$）。** (a) $U_2=0$ 时的 $U_1$–$n$ 相图（$L=36$，$2\theta=32$，$\Delta\tau=0.01$），按 $R_{\mathrm{SF}}(\boldsymbol{K})$ 着色，清晰区分均匀超流相（Uniform SF）与自束缚超流液滴相（Superfluid Droplet）。(b) $n=2$ 时的 $U_1$–$U_2$ 相图（$L=36$），采用相同的 $R_{\mathrm{SF}}(\boldsymbol{K})$ 色标。(c) 实空间二维密度关联 $\langle \hat n_{\boldsymbol{r}} \hat n_{\boldsymbol{0}} \rangle/n^2$（$L=36$，$n=32$，$U_1=5$），直观呈现被真空包围的局域自束缚液滴。(d) $L=36$ 下沿 $\cos(\boldsymbol{K}\cdot\boldsymbol{r})=+1$ 子格方向的径向超流关联 $C_{\mathrm{SF}}(r)/C_{\mathrm{SF}}(0)$，对比均匀超流相（$U_1=0.05, n=1$）与液滴的指数局域行为（$U_1=5, n=32$）。(e) 跨越 $L \in \{18,\ldots,60\}$ 与 $U_1 \in \{5,10,50,100\}$ 的重标度液滴直径 $\xi (U_1/t)^{1/6}$ 随 $N_{\mathrm{tot}}$ 的普适塌缩，与 Bogoliubov 理论预言 $N_{\mathrm{tot}}^{1/6}$（虚线）高度吻合。

---

## 三角晶格液滴标度律

在具有阻挫跃迁 $t > 0$ 的三角晶格（$N = L^2$）上，单粒子能带在布里渊区角点 $\pm\boldsymbol{K}$ 处具有二重简并极小值（$\varepsilon_{\min} = -3t$）。对高达 $60\times 60$ 格点体系（$t=1$）的数值扫描揭示了 $U_2 = 0$ 时的两类基态区域 [图 1(a)]：弱 $U_1$ 下的均匀超流相与强 $U_1$ 下的空间自束缚超流液滴相。在整个均匀超流区域内，$R_{\mathrm{SF}}(\boldsymbol{K}) \to 1$ 且 $C_{\mathrm{SF}}(r)$ 贯穿全系统长程延展 [图 1(d)]，同时伴随由凝聚体干涉诱导的微弱 $2\boldsymbol{K} = \boldsymbol{K}'$ 密度调制谐波 [121]。

当相互作用超过有限尺寸渡越尺度 $U_{1,c}(L,n)$ 时，玻色子自发束缚为直径 $\xi \ll L$ 且外部为真空的局域超流液滴 [图 1(c),(d)]。尽管全局相干性随之消失（$R_{\mathrm{SF}}(\boldsymbol{K}) \to 0$），玻色子在液滴核心内部依然保持局域超流性。尤为显著的是，不同于连续空间中由 Lee-Huang-Yang 排斥修正稳定在不可压缩饱和密度处的量子液滴 [11, 108–113, 122–128]，此处的液滴尺度 $\xi$ 与内部有效密度 $n_{\mathrm{eff}} = N_{\mathrm{tot}}/\xi^2$ 均独立于环境晶格尺寸 $L$，并随 $N_{\mathrm{tot}}$ 与 $U_1$ 呈现出普适幂律标度。

这一可压缩标度律源于液滴核心内部相对密度模的零点量子涨落。将 $U_1 \sum_i (\hat n_{a,i}-\hat n_{b,i})^2$ 在内部密度 $n_{\mathrm{eff}} \sim N_{\mathrm{tot}}/\xi^2$（满足 $U_1 n_{\mathrm{eff}} \gg t$）附近按相对 Bogoliubov 模式 $\hat d_{\boldsymbol{q}} = (\hat a_{\boldsymbol{K}+\boldsymbol{q}}-\hat b_{\boldsymbol{K}+\boldsymbol{q}})/\sqrt{2}$ 展开，可得有能隙的激发谱 $\omega_{\boldsymbol{q}} = \sqrt{\epsilon_{\boldsymbol{q}}(\epsilon_{\boldsymbol{q}} + 4U_1 n_{\mathrm{eff}})}$，其中 $\epsilon_{\boldsymbol{q}} = \varepsilon_{\boldsymbol{K}+\boldsymbol{q}}-\varepsilon_{\boldsymbol{K}} \ge 0$ [121]。零点涨落通过局域味粒子数锁定抵消了裸相互作用代价 $U_1 N_{\mathrm{tot}}$，并留下一项正的束缚涨落能量 $\sim \xi^2 \sqrt{t U_1 n_{\mathrm{eff}}} \sim \xi \sqrt{t U_1 N_{\mathrm{tot}}}$。将该线性束缚能与包络波函数的动能局域化代价 $\sim t N_{\mathrm{tot}}/\xi^2$ 相平衡，立即给出

$$
\xi \sim \left(\frac{t}{U_1}\right)^{1/6} N_{\mathrm{tot}}^{1/6}, \qquad
    \mathrm{IPR} \sim N_{\mathrm{tot}}^{-1/3}, \qquad
    n_{\mathrm{eff}} \sim N_{\mathrm{tot}}^{2/3}. \tag{6}
$$

将 $\xi$ 代回液滴总能量，得到其相对于 $-3t N_{\mathrm{tot}}$ 的额外能量代价为 $E_{\mathrm{drop}} \sim (t U_1)^{1/3} N_{\mathrm{tot}}^{2/3}$；在有限尺寸 $L\times L$ 晶格（$\xi \ll L$）上，一旦满足 $U_1/t \gtrsim \max(N_{\mathrm{tot}}^{-1/2}, N_{\mathrm{tot}}/L^6)$，该液滴能量便低于弱耦合均匀超流相能量 $E_{\mathrm{SF}} \sim U_1 N_{\mathrm{tot}}$。在固定填充密度 $n$ 下，该渡越尺度随 $L^{-1}$ 下降，与直至 $L=42$ 观测到的 $R_{\mathrm{SF}}(\boldsymbol{K})$ 向小 $U_1$ 移动的有限尺寸趋势完全吻合（补充材料图 S2 [121]）。对 $L \in \{18,\ldots,60\}$ 及 $N_{\mathrm{tot}} \in [10^3,10^5]$ 范围内收敛的液滴数据进行 $\xi \propto N_{\mathrm{tot}}^\alpha U_1^{-\beta}$ 拟合，在 $U_1 = 50$（$\Delta\tau = 0.001$）下得到 $\alpha = 0.169(2)$（$\mathrm{IPR} \sim N_{\mathrm{tot}}^{-0.338(5)}$），而跨越 $U_1 \in \{5,10,50,100\}$ 的联合拟合给出 $\alpha = 0.178(4)$ 与 $\beta = 0.158(4)$ [图 1(e)]，与解析预言的 $1/6$ 指数高度一致。进一步引入吸引作用 $U_2 < 0$ 会将液滴压缩至单格点塌缩（Single-Site Collapse），并收窄均匀超流相区域 [图 1(b) 与补充材料图 S2(d)]。

> **FIG. 2. Kagome 晶格相图与配对超流性（$t=1$）。** (a) $U_2=0$ 时的 $U_1$–$n$ 相图（$L=12$，$2\theta=1024$，$\Delta\tau=0.1$），按 $\mathrm{IPR}$ 着色，划分出配对超流相（PSF）与六角塌缩相（Hexagonal Collapse，$\mathrm{IPR} \approx 1/6$）；阴影线区域（$n \ge 10^3, U_1 \ge 10$）标示局域更新的采样刚性区。(b) $n=2$ 时的 $U_1$–$U_2$ 相图（$L=12$），采用相同 $\mathrm{IPR}$ 色标，展示 PSF、六角塌缩以及单格点塌缩（$\mathrm{IPR} \approx 1$）。(c),(d) 共享色标下 PSF 内部（$L=36$，$n=2$，$U_1=0.005$）的实空间二维配对关联 $C_{\mathrm{PSF}}(\boldsymbol{r})/n^2$ 与单粒子关联 $|C_{\mathrm{SF}}(\boldsymbol{r})|/n$。(e) $n=2$ 时 $L=6\text{--}36$ 下的 $R_{\mathrm{PSF}}(\boldsymbol{\Gamma})$ 有限尺寸标度；插图证实在高填充 $n$ 与中等 $U_1$ 下直至 $L=48$ 仍保持稳健的 PSF 序。

> **FIG. 3. 平带六角塌缩机制与关联剖面（$t=1$）。** (a) 平带能量 $\varepsilon_{\mathrm{flat}} = -2t$ 处的紧致局域本征态 $|\psi_{\mathrm{hex}}\rangle$：绕单个六边形交替分布的符号 $(+,-,+,-,+,-)$ 使其向所有外部格点的跃迁严格相消。(b) 六角塌缩相（$L=12$，$n=2$，$U_1=10$）中的实空间二维密度关联 $\langle \hat n_{a,0}\hat n_{a,\boldsymbol{r}}\rangle$，清晰点亮共享参考点 $\boldsymbol{r}=0$ 的两个六格点六边形。(c) 线性坐标下的径向关联剖面对比：$L=48$ 的 PSF（$n=20$，$U_1=0.001$，长程 $C_{\mathrm{PSF}}/n^2 \approx 0.30$ 伴随趋零的 $C_{\mathrm{SF}}/n \approx 0$）与 $L=12$ 的六角塌缩相（$U_1=10$，超出六边形范围即衰减为零）。

---

## Kagome 平带塌缩与配对超流性

在具有阻挫跃迁 $t > 0$ 的 kagome 晶格（$N = 3L^2$ 个格点）上，最低单粒子能带在 $\varepsilon_{\min} = -2t$ 处严格无色散 [114]。由于宏观动能简并阻挫了单玻色子凝聚，弱排斥作用 $U_1$ 稳定了位于 $\boldsymbol{\Gamma}$ 点的配对超流相（PSF）[116, 117, 129–135]：其中单粒子相干性在离开 $\boldsymbol{r}=0$ 后迅速衰减为零，而束缚味对维持着真正的长程序（$R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \to 1$）[图 2(a),(c)–(e) 与图 3(c)]。该玻色 PSF 构成了费米子电荷 $4e$ 超导态 [118–120, 136–140] 的直接玻色对应物——四次方配对凝聚在二次方单粒子相干性缺失的情况下依然存续。

在 $U_2 = 0$ 时增大 $U_1$ 会驱动系统从均匀 PSF 跃迁至六角塌缩相，将全部 $N_{\mathrm{tot}}$ 个玻色子集中到单个六边形的六个边界格点上，呈现 $\mathrm{IPR} \approx 1/6$ [图 2(a) 与图 3(b),(c)]。这一宏观凝聚态直接实现了 kagome 平带的紧致局域本征态（CLS）[114, 115]：围绕单个六边形交替取号 $(+,-,+,-,+,-)$ 的波函数振幅使其向所有邻接外部三角形的跃迁振幅严格相消 [图 3(a)]，从而在将动能精确钉扎在能带极小值 $-2t N_{\mathrm{tot}}$ 的同时，通过局域化密度来优化相对粒子数涨落代价。在极小粒子数下（$U_1 = 20$ 时 $N_b \lesssim 27\text{--}36$）会出现一个更紧凑的有限 $N$ 团簇态，并随着 $L$ 与 $N_{\mathrm{tot}}$ 的增大而消失；而在中等 $U_1 \le 1$ 区域，均匀 PSF 一直延伸至 $n = 2\times 10^4$ 的极高填充与 $L=48$ 尺寸 [图 2(e) 插图及补充材料图 S3 [121]]。图 2(a) 中的阴影区域（$n \ge 10^3, U_1 \ge 10$）标示了定步长局域更新下的自关联采样刚性区。最后，开启 $U_2 < 0$ 一旦使 $|U_2| N_{\mathrm{tot}}$ 超越动能标度，便会打破平带能量平衡，触发从六角塌缩到单格点塌缩（$\mathrm{IPR} \approx 1$）的急剧相变 [图 2(b)]。

---

## 总结与展望

本文建立了将固定粒子数投影与乘积试探凝聚态代数封闭性相结合的无符号问题玻色子投影 QMC 框架。通过消除化学势限制并将单次扫描复杂度降至 $O(N_\tau N^2)$，该方法开启了对数千格点与数百万粒子尺度阻挫玻色体系的无偏基态模拟。证明满足 $\Theta^2 = +I$ 的反幺正时间反演对称性同时保护偶数 $N_b$ 单轨道凝聚态与一般双轨道玻色积和式的权重非负性，进一步澄清了玻色积和式与费米子行列式之间的对称性差异。在阻挫三角晶格与 kagome 晶格上，BPQMC 分别揭示了可压缩临界超流液滴以及与配对超流性竞争的平带六角塌缩态。针对极端高密度区域发展全局或混合更新算法，以及探索具有 $\Theta^2=+I$ 跨味耦合的新型模型，将是极具前景的后续研究方向。

---

## 致谢

我们感谢王磊的有益讨论。于印凯（Y.-K.Y.）和李自翔（Z.-X.L.）感谢国家自然科学基金项目（批准号 12347107、12474146）及北京市自然科学基金项目（批准号 JR25007）的资助。李自翔感谢新基石研究员项目的支持。本工作的核心思想由作者独立提出；在研究讨论、数学推导、程序开发与文稿撰写过程中，作者借助了 Anthropic Claude 4 系列（Claude Opus 4.1）、OpenAI GPT-5 至 GPT-6.1 系列模型（包括 GPT-5-Codex、GPT-5.1-Codex-Max、GPT-5.4 及 GPT-6.1 Sol）以及 Google Gemini Neon 模型进行辅助。作者已深入理解并独立核验了所有推导、代码、数值结果及文本内容，并对全文承担全部责任。

---

## 数据可用性

整理后的相图数据集、精确对角化校验数据及绘图脚本均已公开保存于 BPQMC-paper 代码仓库及文献 [141] 中。

---

## 代码可用性

基于 MIT 开源协议发布的 BPQMC Fortran/MPI 求解器可于文献 [141] 获取。
