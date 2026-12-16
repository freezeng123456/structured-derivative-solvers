# structured-derivative-solvers — 有符号高阶混合偏导、参数灵敏度与 Hermite 对照复核报告

## 1. 复核范围与冻结约束

- **算法与门槛冻结**：未修改 `v6_experiments/improved_algo.py`、`v5_experiments/` 及仓库根目录原有代码；完整保留 `benchmark.py` 原有 28 项冻结断言与 8 项既有审计门槛，并新增 4 项**有符号高阶混合偏导、参数灵敏度与 Hermite 对照（含误差上界与耗时）**检查，全部写入 `v6_experiments/results.json`。
- **运行环境**：单线程 BLAS（`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1`），`benchmark.py` 冻结基准耗时 `0.925s`，全部 12 项审计耗时 `0.4177s`。
- **总体通过情况**：冻结 `v6.1` 门槛 **28 / 28** 通过；原问题与基线审计 **5 / 12** 通过（`original_problem_aligned = false`）。

## 2. 有符号高阶混合偏导与参数灵敏度对照 Hermite（误差上界及耗时）

对不定对称矩阵 $K$（特征值跨越正负号）与有符号向量 $b$，在 $x=0$ 处计算高阶混合偏导 $D^\alpha = \partial^\alpha \exp(b^\top x + \frac{1}{2} x^\top K x)\big|_{x=0}$ 及其全部一阶线性参数灵敏度 $\partial_{b_i} D^\alpha$（$d$ 项）与对称二次参数灵敏度 $\partial_{K_{ij}} D^\alpha$（$d(d+1)/2$ 项）。共构造 3 组不定有符号高阶算例（累计 **58 项输出**：3 项偏导值 + 55 项参数灵敏度），中心差分校验灵敏度相对误差均 $\le 1.82 \times 10^{-10}$。

| 算例（维度 / 总阶数 / 输出数） | $K$ 特征值范围 | 精确递推耗时 | Hermite 2 阶值误差 / 最大误差 | Hermite 上界有效数（中位紧度） | Hermite 仅求值 / 含上界耗时 | `v5.1` RQMC 仅单值误差（`avg_sign` / 耗时） | `v6.1` 状态 |
| --- | --- | ---: | --- | --- | --- | --- | --- |
| `signed_cancel_d4_ord12` ($d=4, |\alpha|=12$, 15 项) | `[-0.502, 0.602]` | `0.330 ms` | `4.84e-02` / `9.54e-01` | **15 / 15** (`603.97×`) | `0.794 ms` / `2.072 ms` | `5.68e+00` (`0.106` / `5.897 ms`) | 未实现 |
| `signed_moderate_d4_ord16` ($d=4, |\alpha|=16$, 15 项) | `[-0.539, 0.522]` | `0.590 ms` | `4.71e-01` / `3.95e+00` | **15 / 15** (`9.85×`) | `0.782 ms` / `1.978 ms` | `8.73e-01` (`0.208` / `5.261 ms`) | 未实现 |
| `signed_high_d6_ord24` ($d=6, |\alpha|=24$, 28 项) | `[-0.400, 0.451]` | `7.556 ms` | `2.27e-03` / `2.27e-03` | **28 / 28** (`2.21×`) | `1.837 ms` / `4.853 ms` | `1.18e-01` (`0.169` / `9.012 ms`) | 未实现 |

主要核查结论：

1. **Hermite 误差上界有效性**：在全部 3 组有符号不定算例的 **58 / 58** 项输出（含偏导值与全部 $\partial_{b_i}, \partial_{K_{ij}}$ 参数灵敏度）上，基于联合范数 $\min(\|E\|_2, \|E\|_F)$ 的 Hermite 截断误差上界均严格大于等于真实误差（无一违背）。在弱耦合高阶算例 `signed_high_d6_ord24` 上，中位上界紧度达到 `2.21×`（最大 `2.31×`）；在近零抵消算例 `signed_cancel_d4_ord12` 上，因个别低阶项抵消导致上界保守（中位 `603.97×`），但仍保持严格上界。
2. **Hermite 耗时对比**：在低阶 $d=4$ 算例上，精确递推状态数较少（`0.330–0.590 ms`），快于 Hermite（`1.978–2.072 ms`）；当阶数与维度升至 $d=6, |\alpha|=24$（28 项输出）时，精确递推耗时升至 `7.556 ms`，Hermite 仅求值耗时 `1.837 ms`（快 `4.11×`），计入全部 28 项误差上界后总耗时 `4.853 ms`（仍快 `1.56×`）。
3. **`v5.1` 线性顶针 RQMC 对比 Hermite**：在 3 组不定有符号算例上，`v5.1` 的 `solve_linear_thimble_rqmc_v51` 仅计算单个偏导值就需要 `5.261–9.012 ms`，比 Hermite 计算全部 15–28 项输出加误差上界的总耗时更慢；同时符号平均 `avg_sign` 仅 `0.106–0.208`，单值相对误差高达 `11.8%–568.1%`（远劣于 Hermite），且未触发熔断器（`circuit_breaker_tripped = false`）。
4. **`v6.1` 覆盖缺口与柯西误差上界核查**：
   - 冻结 `v6.1` 未实现任何有符号高阶混合偏导或参数灵敏度求解器（`original_problem_alignment` 与 `v6_signed_mixed_and_sensitivities` 均失败）。
   - 将 `v6.1` 的 `LocalCauchyBoundEstimator` 直接作用于有符号生成函数 $F(z) = \exp(b^\top z + \frac{1}{2} z^\top K z)$（$d=3$，3 阶）：单次认证耗时 **`70.86 ms`**（超过 Hermite 在 $d=6, |\alpha|=24$ 上完成全部 28 项输出加误差上界耗时 `4.853 ms` 的 `14×`）；其导数范数上界 `1571.39` 对真实 Taylor 系数 $L_2$ 范数 `19.93` 偏松 **`78.84×`**，余项上界 `0.1034` 对真实余项 `0.01146` 偏松 **`9.02×`**。
   - 在近极点检验 `v6_cauchy_near_pole`（$1/(z - 0.2)$，4 阶）上，`LocalCauchyBoundEstimator` 给出的上界 `72337.96` 小于真实导数模长 `75000.0`，**违背上界有效性**（失败）。

## 3. 全部 12 项审计检查明细

| 检查项 | 类别 | 门槛 | 实测结果 | 状态 |
| --- | --- | --- | --- | --- |
| `original_problem_alignment` | alignment | v6.1 solves mixed partial derivatives & sensitivities | 转向振荡积分顶针与局部 Cauchy 界 | **失败** |
| `restored_original_reference_consistency` | original_problem | cauchy_rel < 1e-4 & sens_fd_rel < 1e-6 | cauchy_rel=`2.41e-07`, sens_rel=`8.37e-11` | 通过 |
| `v5_mixed_derivative_accuracy` | v5_comparison | v5.1 rel_err < 0.10 | `0.1279` | **失败** |
| `v6_mixed_derivative_coverage` | v5_comparison | v6.1 solves (K, b, alpha) mixed derivative | `not_implemented` | **失败** |
| `8d_gaussian_cubic_v6_vs_baselines` | oscillatory_integral | v6 rel_err < 0.10 & < real_mc | v6=`1.9987`, tangent=`0.0013`, real=`0.3441` | **失败** |
| `8d_goe_v6_vs_baselines` | oscillatory_integral | v6 rel_err < 0.10 & < real_mc | v6=`1.31e-15`, tangent=`1.62e-16`, real=`0.6628` | 通过 |
| `v6_cauchy_regular_exp` | cauchy_bound | valid upper bound (>= 1.0) | `3.2619` (`18.84 ms`) | 通过 |
| `v6_cauchy_near_pole` | cauchy_bound | valid upper bound (>= 75000.0) | `72337.96` (`20.19 ms`) | **失败** |
| `signed_high_order_hermite_bounds` | signed_hermite_audit | 58/58 bounds valid & fd_sens_rel < 1e-6 | `58/58`, max_fd=`1.82e-10` | 通过 |
| `v5_rqmc_vs_hermite_signed` | signed_hermite_audit | v5.1 RQMC matches/beats Hermite on 3 signed cases | 误差 `11.8%-568.1%`，耗时慢于 Hermite | **失败** |
| `v6_signed_mixed_and_sensitivities` | signed_hermite_audit | v6.1 solves signed mixed derivatives & sensitivities | `not_implemented` | **失败** |
| `v6_cauchy_bound_on_signed_gf` | signed_hermite_audit | valid upper bounds on signed $F(z)$ | 导数界 `78.84×`、余项界 `9.02×`、`70.86 ms` | 通过 |

## 4. 原始数据索引

- 完整结构化对比数据与全部 28 项冻结断言记录见同目录 `results.json`（字段：`frozen_v6_checks`、`original_baseline_audit.comparisons.signed_high_order_vs_hermite`、`original_baseline_audit.comparisons.cauchy_bounds`、`verification_summary`）。
- 复核脚本见同目录 `original_baseline_audit.py`，主验收入口见 `benchmark.py`。
