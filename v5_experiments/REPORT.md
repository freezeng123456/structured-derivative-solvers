# 07 `structured-derivative-solvers` v5.1 实测报告

## 运行环境
- 独立虚拟环境：`$GEMINI_WORKSPACE_DIR/v5_venv`（Python 3.9.6, NumPy 2.0.2, SciPy 1.13.1）
- 单线程 BLAS 约束下运行，总耗时：`0.043 s`（实测数据见 `results.json`）

## 红队测试（`red_team_v5`）
- **零点分腔路由测试（`zero_point_partitioned_cavity`）**：
  - 精确零点成功路由至分腔处理（`n_routed_to_cavity = 1`），零点处二阶导数核对值 `D2_at_exact_zero = 0.0`，联合范数界 `joint_norm_bound = 2.5515e+08`，避免奇异点数值失效。

## 基准测试（`benchmarks`）
- **4 维 GOE 线性顶针 RQMC（`linear_thimble_goe_4d`）**：
  - 估计值 `0.01852 ± 0.00154`，平均符号 `avg_sign = 0.1373`，熔断器未触发（`circuit_breaker_tripped = false`），状态 `CERTIFIED_THIMBLE_RQMC`，耗时 `0.0416 s`。
