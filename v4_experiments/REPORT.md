# 项目 07（`structured-derivative-solvers`）v4.1 算法修复与基准实验报告

## 1. 实验目标与环境配置

本报告记录针对上一轮同行评审指出的数值缺陷所完成的 v4.1 核心算法重构、红队反例验证与 v3 对标实验。所有计算均在单线程 BLAS 环境下执行（`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1`），运行环境为 Linux x86_64（Python 3，NumPy 2.1.3，SciPy 1.15.2，mpmath 1.3.0）。全套红队测试与基准对标脚本 `benchmark.py` 单次完整运行总耗时 **6.41 s**，所有真值均由 50 位十进制精度 `mpmath` 递推（多指标动态规划）给出。

本次实现采用纯 Python + NumPy/SciPy 自包含方案，未引入 C 扩展；若后续需要以 C/EFT（如 `Dot2` 双双精度）进一步压低极高阶求和的舍入误差，应将其置于独立编译单元并添加 `#pragma STDC FP_CONTRACT OFF`，避免 `-O3` 下的硬件 FMA 融合破坏无误差变换的精度保证。

## 2. 审稿 Must-Fix 修复项落实情况

### 2.1 复鞍点白化门控、复对称主平方根与多鞍点合并
- **严格正定门控**：对相位函数 $\Phi(z) = -\frac{1}{2} z^T z + \sum_{j=1}^n \log h_{\alpha_j}(b_j + (Sz)_j;\, d_j)$，在任意候选鞍点 $z^*$ 处先构造复对称负 Hessian $H(z^*) = -\nabla^2 \Phi(z^*)$，通过 `eigvalsh(H.real)` 严格检验 $\lambda_{\min}(\operatorname{Re}(H)) > 10^{-6}$ 及特征值全部位于开右半平面。凡不满足条件者直接拒绝白化，禁止沿发散方向旋转积分路径。
- **复对称主平方根替代复 Cholesky**：通过 `scipy.linalg.sqrtm` 计算 $H$ 的主平方根（$r=1$ 时直接取实部为正的主枝），对称化求逆得到 $C = H^{-1/2}$，并额外校验 $\|C H C - I_r\|_F < 10^{-7}$、$\lambda_{\min}(\operatorname{Re}(C^T C)) > 10^{-6}$（保证实轴无穷远处高斯衰减）以及 $\lambda_{\min}(\operatorname{Re}(C)) > 0$（保证定向连续变形）。
- **多鞍点与对称双鞍点检测合并**：采用多起点阻尼复牛顿法并补齐 $-z^*, \overline{z^*}, -\overline{z^*}$ 对称镜像，筛选峰高在主峰 $10^{-6}$ 倍以内的全部有效鞍点。当多个有效鞍点具有相同虚部偏移 $y_0$（例如 $b=0$ 时的对称双鞍点 $\pm\sqrt{\alpha}$，或 $K=-1, b=1, \alpha=20$ 时的 $\pm\frac{\sqrt{79}}{2} + \frac{i}{2}$）时，在公共平移实轴 $x + i y_0$ 上构造光滑高斯单位分解 $\sum_m \pi_m(x) \equiv 1$ 分别局部白化积分并求和；若有效鞍点虚部不同或全部被拒，则安全回退至无移位正权 Gauss–Hermite 求积。

### 2.2 路径 B：强制 $\operatorname{diag}(E)\equiv 0$、无除法 Cavity $\Delta_1/\Delta_2$ 与修正截断界
- **强制零对角残差**：低秩裁剪 $K_r = U_r \Lambda_r U_r^T$ 后，将原始残差 $E_{\text{raw}} = K - K_r$ 的对角元吸收回对角向量 $d$，显式置零 $\operatorname{diag}(E)$，保证恒等分解 $K = \operatorname{diag}(d) + K_r + E$ 与 $\max_i |E_{ii}| = 0.0$。
- **无除法 Cavity 形式**：利用 $\operatorname{diag}(E)\equiv 0$，将一阶扰动 $\Delta_1$ 与二阶扰动 $\Delta_2$（含同边、共点三元组与不交双边四元组三类拓扑）全部改写为缺省乘积 $\prod_{m\notin S} h_{\alpha_m}$ 的累加形式，完全消除对 $h_{\alpha_j}$ 的除法，从而根除 $h_{\alpha_j}\to 0$ 附近的 $O(h_{\alpha_j}^{-2})$ 灾难性相消。
- **修正离散截断界**：在各求积节点 $q$ 上按 $\rho_j = \max_{1\le\nu\le\alpha_j}\big(\alpha_j^{\underline{\nu}}\bar{h}_{\alpha_j-\nu}/\tilde{h}_j\big)^{1/\nu}$（非退化处 $\tilde{h}_j = \bar{h}_{\alpha_j}$，零点附近取 $\max_{m\le\alpha_j}\bar{h}_m$ 以保持上界严格成立）计算 $M_E(z_q) = \sum_{j<k}|E_{jk}|\rho_j\rho_k$，并以节点权 $\bar{H}_0(z_q)|W_q|$ 汇总 $k=m+1,\dots,\lfloor|\alpha|/2\rfloor$ 阶余项。代码中显式标注 `bound_type = "discrete_quadrature_perturbation_remainder"`，明确其仅界定离散求积和的扰动截断误差，不含连续积分的求积离散误差。

### 2.3 正权求积规则与路径 C（Student-$t$ RQMC + 最优 $\hat{\beta}$ + 符号问题熔断）
- **正权求积**：全面采用概率型 Gauss–Hermite 规则（所有阶数严格满足 $W_q > 0, \sum |W_q| = 1$），并实现带正权校验的加权 Hermite–Leja 规则（实测 $m=4, 8$ 保持纯 Leja 正权，$m=12, 16$ 出现非正权时自动回退至同阶正权 Gauss–Hermite），彻底替代第 4 层即出现负权的 Genz–Keister 规则。
- **路径 C 改进**：基于随机置乱 Sobol' 序列，采用重尾 Student-$t$（$\nu=7, \sigma_t=1.05$）逆分布映射替代标准正态 $\Phi^{-1}$，使重要性权与多项式乘积在 $[0,1]^d$ 边界平滑趋零；对残差隐变量 $z_E$ 采用对偶配对 $(z_r, \pm z_E)$；以已知精确低秩解 $I_0$ 为控制变量，通过跨重复留一交叉拟合计算无偏最优回归系数 $\hat{\beta}$；引入平均符号率 $S_{\text{sign}} = |\hat{I}|/\widehat{\mathbb{E}}[|F|]$ 与相对标准误 $\text{RSE}$ 双指标熔断机制，当 $S_{\text{sign}} < 0.05$ 时触发 `SIGN_PROBLEM_CIRCUIT_BREAKER` 并置 `certified=False`。

## 3. 红队反例测试结果

四项红队反例测试全部通过断言，核心实测数据如下：

| 测试编号 | 算例设定 | 50 位真值 | 旧方案 / 故障表现 | v4.1 实测结果 | 相对误差 | 判定 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 红队 1a | $n=1, b=1, K=-1, \alpha=20$（探测 $z=5i$） | $-1.619346\times 10^8$ | $z=5i$ 处 $\operatorname{Re}(H)=-0.25\le 0$，强行白化发散 | 门控拒绝 $z=5i$；双鞍点 POU 合并 | $6.66\times 10^{-13}$ | 通过 |
| 红队 1b | $n=1, b=9, K=-1, \alpha=20$（精确鞍点 $z_2^*=5i$） | $4.532943\times 10^{17}$ | $z_2^*=5i$ 为 $\Phi'=0$ 精确根且 $H=-0.25$ | 识别并拒绝 $z_2^*=5i$，安全切换回退 | $3.81\times 10^{-15}$ | 通过 |
| 红队 2a | $n=1, b=0, K=1, \alpha=20$ | $6.547291\times 10^8$ | 单鞍点白化相对误差 `50.00%`（假收敛） | 检测 2 个对称鞍点并 POU 合并 | $2.66\times 10^{-14}$ | 通过 |
| 红队 2b | $n=1, b=0, K=-1, \alpha=20$ | $6.547291\times 10^8$ | 单鞍点白化相对误差 `50.00%`（假收敛） | 检测 2 个对称鞍点并 POU 合并 | $2.66\times 10^{-14}$ | 通过 |
| 红队 2c | $n=2, b=0, K_{12}=1, \alpha=(8,8)$ | $40320.0$ | 无有效鞍点时易失稳 | 安全回退正权 GH | $9.02\times 10^{-15}$ | 通过 |
| 红队 3 | $h_2(1+\delta;-1)$ 零点 $\Delta_2$（$\delta=0$） | $-0.10092928$ | 除法形式在 $\delta=10^{-15}$ 误差 $8.2\times 10^{13}$，$\delta=0$ 为 `NaN/Inf` | 无除法 Cavity 形式；$\max\|E_{ii}\|=0.0$ | $1.38\times 10^{-16}$ | 通过 |

说明：对于红队 1，严格写出 $f(x)=\exp(\frac{1}{2}Kx^2+bx)$ 在 $K=-1$ 下的 Hubbard–Stratonovich 相位 $\Phi(z)=-\frac{1}{2}z^2+\alpha\log(b+iz)$，其驻点方程为 $z^2-ibz-\alpha=0$。当 $b=1,\alpha=20$ 时精确驻点为 $\pm\frac{\sqrt{79}}{2}+\frac{i}{2}$（红队 1a 同时在 $z=5i$ 处实测 $H(5i)=-0.25$ 被门控拒绝）；当 $b=9,\alpha=20$ 时 $z_1^*=4i$（$H=+0.2$）与 $z_2^*=5i$（$H=-0.25$）为精确驻点（红队 1b 验证牛顿法落入 $z_2^*=5i$ 后仍能正确拒绝并无损切换）。

红队 3 零点附近的 $\Delta_2$ 误差对比明细如下：

| 偏移 $\delta$ | $|h_{\alpha_0}|$ | 除法版 $\Delta_2$ 相对误差 | v4.1 无除法 Cavity $\Delta_2$ 相对误差 |
| :--- | :--- | :--- | :--- |
| $10^{-4}$ | $2.00\times 10^{-4}$ | $3.65\times 10^{-9}$ | $1.37\times 10^{-16}$ |
| $10^{-8}$ | $2.00\times 10^{-8}$ | $2.87\times 10^{0}$ | $1.38\times 10^{-16}$ |
| $10^{-12}$ | $2.00\times 10^{-12}$ | $1.86\times 10^{7}$ | $2.75\times 10^{-16}$ |
| $10^{-15}$ | $2.22\times 10^{-15}$ | $8.20\times 10^{13}$ | $2.75\times 10^{-16}$ |
| $0.0$ | $0.0$ | `NaN/Inf` | $1.38\times 10^{-16}$ |

在 6 维随机对称矩阵截断界检验中，实测 0 阶离散截断界 `4.2015` 严格覆盖真实余项 `0.0891`，2 阶离散截断界 `1.4494` 严格覆盖真实余项 `0.0115`。

## 4. 对标 v3 的基准对比实验

### 4.1 精确低秩（$r\in\{1,2,3\}$）与强振荡（$\gamma\in[0.4, 3.5]$）回归测试
在 $n=6, \alpha_i=2$、$r\in\{1,2,3\}$ 与振荡强度 $\gamma\in\{0.4, 1.5, 3.5\}$ 共 9 组精确低秩不定矩阵上，v4.1 正权 Gauss–Hermite 求积（$\min W_q > 0, \sum|W_q|=1.0$）全部保持机器精度：相对误差分布在 $1.56\times 10^{-16}$ 至 $9.18\times 10^{-15}$ 之间，单算例耗时 1.2–6.2 ms，未发生任何精度退化。

### 4.2 稠密慢衰减与平谱不定 GOE（$n=8, \alpha_i=2, r=3$）逐项对比
下表对比 v3 截断解（未做零对角吸收）、v4.1 路径 B（强制 $\operatorname{diag}(E)\equiv 0$ + Cavity $\Delta_1+\Delta_2$）与 v4.1 路径 C（Student-$t$ RQMC + 留一最优 $\hat{\beta}$ 控制变量，采样量 $16\times 2^{11}=32768$）：

| 算例 | $\|E\|_F/\|K\|_F$ (v4) | v3 截断相对误差 (耗时) | v4.1 路径 B 相对误差 (提升 / 耗时) | v4.1 路径 C 相对误差 (耗时) | 路径 C 诊断 ($\hat{\beta}, S_{\text{sign}}$, 状态) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `dense_slow_decay_p2.0` | 6.68% | 16.2932% (1.4 ms) | **0.0250%** (652.1x / 10.9 ms) | 0.0817% (1.02 s) | $\hat{\beta}=1.157, S_{\text{sign}}=0.931$, `CERTIFIED_RQMC_CV` |
| `dense_slow_decay_p1.5` | 13.84% | 31.2599% (3.2 ms) | 0.1077% (290.2x / 14.7 ms) | **0.0587%** (0.88 s) | $\hat{\beta}=1.265, S_{\text{sign}}=0.901$, `CERTIFIED_RQMC_CV` |
| `goe_indefinite_low_res` | 3.20% | 5.8393% (1.3 ms) | **0.0238%** (245.0x / 10.7 ms) | 0.1445% (0.79 s) | $\hat{\beta}=0.998, S_{\text{sign}}=0.104$ (VRF 46.4x), `CERTIFIED_RQMC_CV` |
| `goe_indefinite_mid_res` | 8.90% | 59.6576% (1.1 ms) | **3.0375%** (19.6x / 20.6 ms) | 3.5255% (0.85 s) | $\hat{\beta}=0.652, S_{\text{sign}}=0.167$, `CERTIFIED_RQMC_CV` |
| `goe_flat_strong_sign_problem` | 37.62% | 352.93% (1.2 ms) | 383.97% (0.9x / 22.8 ms) | 85.60% (0.91 s) | $\hat{\beta}=0.774, S_{\text{sign}}=0.0253, \text{RSE}=1.375$, `SIGN_PROBLEM_CIRCUIT_BREAKER` |

关键观察：
1. 在与 v3 背景残差区间（2.5%–11%）对应的稠密慢衰减与中低残差不定 GOE 算例上，路径 B 在仅约 10–21 ms 的代价下将相对误差相对 v3 降低 **19.6 倍至 652.1 倍**，并将 `dense_slow_decay_p2.0` 与 `goe_indefinite_low_res` 压至 **0.024%–0.025%**。
2. 路径 C 在非极端符号问题算例中均保持有效样本比 `ess_ratio = 0.643`（无边界奇性爆点），在 `goe_indefinite_low_res` 上相关性 $\rho_{FG}=0.9963$，最优 $\hat{\beta}$ 带来 **46.4 倍** 方差缩减；在 `dense_slow_decay_p1.5`（残差 13.84%）上精度（0.0587%）进一步优于二阶微扰路径 B（0.1077%）。
3. 在强不定平谱 GOE（特征值分布于 $[-4.00, 3.82]$、残差 37.62%）上，二阶微扰已超出收敛半径，而路径 C 观测到平均符号率跌至 $S_{\text{sign}}=0.0253 < 0.05$ 且 $\text{RSE}=137.5\%$，熔断器按预期触发 `SIGN_PROBLEM_CIRCUIT_BREAKER`，拒绝输出虚假认证结果。

## 5. 遗留局限与后续方向

1. **强符号问题平谱 GOE 仍无多维低成本精确解**：当平谱不定矩阵残差超过 ~30% 且特征值正负强抵消时，微扰级数发散且实轴/重尾重要性采样均受符号问题制约；当前熔断机制只能诚实拒签，无法在多项式采样量内消除符号问题，后续需结合复流形 Lefschetz thimble 或针对中等维度直接走稀疏化张量收缩。
2. **离散截断界在较大残差处偏保守**：`discrete_perturbation_bound` 基于绝对值三角不等式，虽然在全部算例中严格有效，但当高阶节点处 $M_E(z_q)$ 较大时（如 `goe_indefinite_mid_res`），上界会出现数个量级的放大，仅适合残差较小（如 $\|E\|_F/\|K\|_F \lesssim 5\%$）时的严格认证。
3. **高阶 Cavity $\Delta_2$ 的维度扩展性**：当前不交双边枚举复杂度为 $O(n^4)$，在 $n=8$ 时仅需约 10–20 ms，但若推广至 $n \gtrsim 30$，应改为基于前缀/后缀乘积或图结构稀疏化的 $O(n^2)$ 递推实现。
4. **C/EFT 扩展预留**：本轮在纯 Python float64 下已完成全部红队与基准验证；若后续处理 $|\alpha| \gg 40$ 的极端振荡算例，可在独立 C 编译单元中接入带 `#pragma STDC FP_CONTRACT OFF` 的 `Dot2` 累加器。
