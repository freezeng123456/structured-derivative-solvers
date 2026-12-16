"""
07_structured-derivative-solvers (v5.1) reproducible benchmark & red-team suite.
"""

from __future__ import annotations

import json
import time

import numpy as np

from improved_algo import (
    eval_hermite_derivatives,
    joint_norm_remainder_bound_v51,
    partitioned_cavity_delta1_delta2_v51,
    solve_linear_thimble_rqmc_v51,
)


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(202605)
    results = {"red_team_v5": {}, "benchmarks": {}}

    # Red-Team 1: Zero-point singularity test for partitioned Cavity Delta_2
    # h_2(u; d=-1) = u^2 - 1 vanishes identically at u = 1.0
    n = 6
    alpha = [2] * n
    d = np.full(n, -1.0)
    E = 0.05 * (np.ones((n, n)) - np.eye(n))
    u_zero = np.ones((4, n), dtype=np.complex128)
    u_zero[1:, :] += rng.normal(0.0, 0.5, size=(3, n))
    H0, H1, H2, tables = eval_hermite_derivatives(u_zero, d, alpha)
    P0, D1, D2, n_cav = partitioned_cavity_delta1_delta2_v51(H0, H1, H2, tables, E)
    assert np.all(np.isfinite(D2)), "NaN/Inf in partitioned Cavity Delta_2 at exact zero!"
    assert n_cav >= 1, "Failed to route exact zero node to division-free cavity!"
    bound_joint = joint_norm_remainder_bound_v51(tables, E, alpha, np.full(4, 0.25), order=2)
    results["red_team_v5"]["zero_point_partitioned_cavity"] = {
        "n_routed_to_cavity": n_cav,
        "D2_at_exact_zero": float(D2[0].real),
        "joint_norm_bound": bound_joint,
    }

    # Benchmark: Linear Thimble Student-t RQMC on symmetric GOE kernel
    n_g = 4
    G = rng.standard_normal((n_g, n_g))
    K_goe = 0.25 * (G + G.T) / np.sqrt(n_g)
    b_goe = np.full(n_g, 0.5)
    res_th = solve_linear_thimble_rqmc_v51(K_goe, b_goe, [2] * n_g, n_replicates=8, n_qmc_pow2=10)
    results["benchmarks"]["linear_thimble_goe_4d"] = res_th

    results["elapsed_s"] = round(time.perf_counter() - t0, 3)
    with open("results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
