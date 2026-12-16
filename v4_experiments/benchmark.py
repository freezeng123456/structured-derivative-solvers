"""v4.1 Red-Team Counterexample Suite & Benchmark vs v3.

Run with single-threaded BLAS:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 benchmark.py
"""

from __future__ import annotations

import json
import math
import os
import time
from typing import Any, Dict, List

import mpmath as mp
import numpy as np

from improved_algo import (
    cavity_delta1_delta2,
    check_and_whiten_hessian,
    discrete_perturbation_bound,
    eval_hermite_derivatives,
    exact_derivative_mpmath,
    find_saddle_points,
    gauss_hermite_prob_rule,
    hermite_leja_positive_rule,
    log_phase_grad_hess,
    naive_division_delta2,
    solve_path_c_rqmc,
    solve_quadrature_v4,
    split_matrix_zero_diag_residual,
)


def rel_err(est: float, exact_mp: mp.mpf) -> float:
    ex = float(exact_mp)
    denom = max(abs(ex), 1e-300)
    return float(abs(est - ex) / denom)


def exact_delta2_mpmath(u: np.ndarray, d: np.ndarray, E: np.ndarray, alpha: List[int], dps: int = 50) -> mp.mpf:
    """50-digit mpmath exact Delta_2 for a single node u (shape (n,)), diag(E)==0."""
    n = len(alpha)
    with mp.workdps(dps):
        h0 = []
        h1 = []
        h2 = []
        for j, aj in enumerate(alpha):
            uj = mp.mpf(repr(float(u[j])))
            dj = mp.mpf(repr(float(d[j])))
            tbl = [mp.mpf(1)]
            if aj >= 1:
                tbl.append(uj)
            for m in range(2, aj + 1):
                tbl.append(uj * tbl[m - 1] + (m - 1) * dj * tbl[m - 2])
            h0.append(tbl[aj])
            h1.append(aj * tbl[aj - 1] if aj >= 1 else mp.mpf(0))
            h2.append(aj * (aj - 1) * tbl[aj - 2] if aj >= 2 else mp.mpf(0))

        def cav(excl):
            p = mp.mpf(1)
            for m in range(n):
                if m not in excl:
                    p *= h0[m]
            return p

        edges = [(j, k, mp.mpf(repr(float(E[j, k])))) for j in range(n) for k in range(j + 1, n) if E[j, k] != 0.0]
        total = mp.mpf(0)
        for j, k, ejk in edges:
            total += mp.mpf("0.5") * ejk * ejk * h2[j] * h2[k] * cav((j, k))
        for i1 in range(len(edges)):
            j1, k1, e1 = edges[i1]
            for i2 in range(i1 + 1, len(edges)):
                j2, k2, e2 = edges[i2]
                e12 = e1 * e2
                if j1 == j2:
                    total += e12 * h2[j1] * h1[k1] * h1[k2] * cav((j1, k1, k2))
                elif j1 == k2:
                    total += e12 * h2[j1] * h1[k1] * h1[j2] * cav((j1, k1, j2))
                elif k1 == j2:
                    total += e12 * h2[k1] * h1[j1] * h1[k2] * cav((k1, j1, k2))
                elif k1 == k2:
                    total += e12 * h2[k1] * h1[j1] * h1[j2] * cav((k1, j1, j2))
                else:
                    total += e12 * h1[j1] * h1[k1] * h1[j2] * h1[k2] * cav((j1, k1, j2, k2))
        return total


# ---------------------------------------------------------------------------
# Red-Team 1: Complex Saddle Whitening Gate (Re(H) not > 0 at z_2* = 5i)
# ---------------------------------------------------------------------------

def run_red_team_1() -> Dict[str, Any]:
    # Case 1a: Exact prompt parameters n=1, b=1, K=-1, alpha=20
    K = np.array([[-1.0]])
    b1 = np.array([1.0])
    alpha = [20]
    exact_1 = exact_derivative_mpmath(K, b1, alpha, dps=50)

    # Probe H(5i) directly under HS factor S = [[1j]], d = [0.0]
    S_1d = np.array([[1j]], dtype=np.complex128)
    d_zero = np.array([0.0])
    _, _, H_5i_b1, ok_5i = log_phase_grad_hess(np.array([5.0j]), b1, d_zero, S_1d, alpha)
    wc_5i_b1 = check_and_whiten_hessian(H_5i_b1)
    assert ok_5i and abs(H_5i_b1[0, 0].real - (-0.25)) < 1e-12
    assert not wc_5i_b1.accepted, "Whitening MUST reject z=5i where Re(H) = -0.25 <= 0"

    res_1a = solve_quadrature_v4(K, b1, alpha, rank=1, gh_order=16, use_saddle_whitening=True, absorb_initial_diag=False)
    err_1a = rel_err(res_1a["I0"], exact_1)
    assert math.isfinite(res_1a["I0"]) and err_1a < 1e-12, f"RT1a failed: rel_err={err_1a}"

    # Case 1b: Companion exact-saddle case n=1, b=9, K=-1, alpha=20
    # Here Phi'(z) = 0 has EXACT roots z_1* = 4i (H = +0.2 > 0) and z_2* = 5i (H = -0.25 < 0).
    b9 = np.array([9.0])
    exact_9 = exact_derivative_mpmath(K, b9, alpha, dps=50)
    valid_s, rejected_s = find_saddle_points(b9, d_zero, S_1d, alpha, extra_starts=[np.array([5.05j])])
    found_5i_rejected = any(abs(sp.z[0] - 5.0j) < 1e-6 and not sp.whitening.accepted for sp in rejected_s)
    assert found_5i_rejected, "RT1b MUST detect z_2*=5i and reject it via Re(H) <= 0"

    res_1b = solve_quadrature_v4(K, b9, alpha, rank=1, gh_order=16, use_saddle_whitening=True, absorb_initial_diag=False)
    err_1b = rel_err(res_1b["I0"], exact_9)
    assert math.isfinite(res_1b["I0"]) and err_1b < 1e-12, f"RT1b failed: rel_err={err_1b}"

    return {
        "passed": True,
        "case_1a_n1_b1_Kneg1_a20": {
            "exact_50dps": mp.nstr(exact_1, 18),
            "v4_estimate": res_1a["I0"],
            "rel_err": err_1a,
            "mode": res_1a["mode"],
            "probe_z_5i_H_real": float(H_5i_b1[0, 0].real),
            "probe_z_5i_whitening_accepted": wc_5i_b1.accepted,
            "probe_z_5i_reason": wc_5i_b1.reason,
            "elapsed_s": res_1a["elapsed_s"],
        },
        "case_1b_n1_b9_Kneg1_a20_exact_z2_5i": {
            "exact_50dps": mp.nstr(exact_9, 18),
            "v4_estimate": res_1b["I0"],
            "rel_err": err_1b,
            "mode": res_1b["mode"],
            "z2_5i_detected_and_rejected": found_5i_rejected,
            "saddles_valid": len(valid_s),
            "saddles_rejected": len(rejected_s),
            "elapsed_s": res_1b["elapsed_s"],
        },
    }


# ---------------------------------------------------------------------------
# Red-Team 2: Symmetric Double Saddle b = 0 (No 50% False Convergence)
# ---------------------------------------------------------------------------

def run_red_team_2() -> Dict[str, Any]:
    cases = [
        ("n1_b0_Kpos1_a20", np.array([[1.0]]), np.array([0.0]), [20], 1),
        ("n1_b0_Kneg1_a20", np.array([[-1.0]]), np.array([0.0]), [20], 1),
        ("n2_b0_offdiag_a8_8", np.array([[0.0, 1.0], [1.0, 0.0]]), np.array([0.0, 0.0]), [8, 8], 2),
    ]
    out: Dict[str, Any] = {"passed": True, "cases": {}}
    for name, K, b, alpha, r in cases:
        exact = exact_derivative_mpmath(K, b, alpha, dps=50)
        res_v3_single = solve_quadrature_v4(
            K, b, alpha, rank=r, gh_order=12, use_saddle_whitening=True, force_single_saddle_legacy=True, absorb_initial_diag=False
        )
        res_v4 = solve_quadrature_v4(
            K, b, alpha, rank=r, gh_order=12, use_saddle_whitening=True, force_single_saddle_legacy=False, absorb_initial_diag=False
        )
        err_v3 = rel_err(res_v3_single["I0"], exact)
        err_v4 = rel_err(res_v4["I0"], exact)
        if r == 1:
            assert abs(err_v3 - 0.5) < 1e-4, f"Expected ~50% error for legacy single saddle, got {err_v3}"
        assert err_v4 < 1e-11, f"RT2 {name} failed: rel_err={err_v4}"
        out["cases"][name] = {
            "exact_50dps": mp.nstr(exact, 18),
            "v3_legacy_single_saddle_rel_err": err_v3,
            "v4_multi_saddle_estimate": res_v4["I0"],
            "v4_multi_saddle_rel_err": err_v4,
            "v4_mode": res_v4["mode"],
            "saddles_valid": res_v4["saddles_valid"],
            "elapsed_s": res_v4["elapsed_s"],
        }
    return out


# ---------------------------------------------------------------------------
# Red-Team 3: Cavity Delta_2 Near h_{alpha_j} Zeros + diag(E)==0 + Truncation Bound
# ---------------------------------------------------------------------------

def run_red_team_3() -> Dict[str, Any]:
    # h_2(u; d=-1) = u^2 - 1 has exact zero at u = 1.0
    d = np.array([-1.0, -1.0, 0.5, 0.5])
    alpha = [2, 2, 2, 2]
    E = np.array([
        [0.0, 0.12, -0.07, 0.05],
        [0.12, 0.0, 0.09, -0.04],
        [-0.07, 0.09, 0.0, 0.08],
        [0.05, -0.04, 0.08, 0.0],
    ])
    deltas = [1e-4, 1e-8, 1e-12, 1e-15, 0.0]
    zero_tests = []
    for delta in deltas:
        u = np.array([1.0 + delta, 1.0 - 0.5 * delta, 0.7, -0.4])
        exact_d2 = exact_delta2_mpmath(u, d, E, alpha, dps=50)
        H0, H1, H2, _ = eval_hermite_derivatives(u[None, :], d, alpha)
        _, _, d2_cav = cavity_delta1_delta2(H0, H1, H2, E)
        err_cav = rel_err(float(d2_cav[0]), exact_d2)
        assert err_cav < 1e-14, f"Cavity Delta_2 failed at delta={delta}: rel_err={err_cav}"

        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            d2_naive = naive_division_delta2(H0, H1, H2, E)
        val_naive = float(d2_naive[0])
        err_naive = rel_err(val_naive, exact_d2) if math.isfinite(val_naive) else float("inf")
        zero_tests.append({
            "delta": delta,
            "abs_h_alpha_0": float(abs(H0[0, 0])),
            "exact_Delta2": float(exact_d2),
            "cavity_Delta2": float(d2_cav[0]),
            "cavity_rel_err": err_cav,
            "naive_rel_err": err_naive if math.isfinite(err_naive) else "NaN/Inf",
        })

    # Verify diag(E) == 0 enforcement and discrete perturbation bound rigor
    rng = np.random.default_rng(42)
    M = rng.standard_normal((6, 6))
    K_test = 0.2 * (M + M.T) / math.sqrt(6.0)
    b_test = np.array([1.2, -0.8, 0.9, -1.1, 0.7, 1.0])
    alpha_test = [2, 2, 2, 2, 2, 2]
    split = split_matrix_zero_diag_residual(K_test, rank=2, zero_diag_enforce=True)
    diag_e_max = float(np.max(np.abs(np.diag(split.E))))
    assert diag_e_max == 0.0, f"diag(E) not zero: {diag_e_max}"
    recon_err = float(np.linalg.norm(np.diag(split.d) + split.K_r + split.E - K_test, "fro"))
    assert recon_err < 1e-14

    # Use exact GH order (total_alpha//2 + 1 = 7) on unshifted real contour so quadrature error is ~0
    exact_6 = exact_derivative_mpmath(K_test, b_test, alpha_test, dps=50)
    res_b = solve_quadrature_v4(K_test, b_test, alpha_test, rank=2, gh_order=7, use_saddle_whitening=False, compute_path_b=True)
    actual_rem_0 = abs(float(exact_6) - res_b["I0"])
    actual_rem_2 = abs(float(exact_6) - res_b["I_path_b"])
    assert res_b["bound_0_discrete"] >= actual_rem_0 * (1.0 - 1e-12), "bound_0 violated!"
    assert res_b["bound_2_discrete"] >= actual_rem_2 * (1.0 - 1e-12), "bound_2 violated!"

    return {
        "passed": True,
        "near_zero_delta2_tests": zero_tests,
        "diag_E_max_abs": diag_e_max,
        "split_reconstruction_fro_err": recon_err,
        "bound_rigor_check": {
            "exact": float(exact_6),
            "actual_rem_order0": actual_rem_0,
            "bound_order0_discrete": res_b["bound_0_discrete"],
            "bound_0_valid": res_b["bound_0_discrete"] >= actual_rem_0,
            "actual_rem_order2": actual_rem_2,
            "bound_order2_discrete": res_b["bound_2_discrete"],
            "bound_2_valid": res_b["bound_2_discrete"] >= actual_rem_2,
            "bound_type": res_b["bound_type"],
        },
    }


# ---------------------------------------------------------------------------
# Benchmark Suite A: Exact Low-Rank (r in {1,2,3}) & Strong Oscillation (gamma in [0.4, 3.5])
# ---------------------------------------------------------------------------

def run_suite_low_rank_oscillation() -> Dict[str, Any]:
    results = []
    # Check positive quadrature weights (GH and Leja)
    quad_checks = {}
    for m in [4, 8, 12, 16]:
        _, w_gh = gauss_hermite_prob_rule(m)
        _, w_leja, used_leja = hermite_leja_positive_rule(m)
        assert np.all(w_gh > 0.0) and abs(np.sum(np.abs(w_gh)) - 1.0) < 1e-13
        assert np.all(w_leja > 0.0) and abs(np.sum(np.abs(w_leja)) - 1.0) < 1e-10
        quad_checks[f"m={m}"] = {
            "gh_min_w": float(np.min(w_gh)),
            "gh_sum_abs_w": float(np.sum(np.abs(w_gh))),
            "leja_min_w": float(np.min(w_leja)),
            "leja_used_pure_leja": used_leja,
        }

    rng = np.random.default_rng(101)
    for r in [1, 2, 3]:
        for gamma in [0.4, 1.5, 3.5]:
            n = 6
            U, _ = np.linalg.qr(rng.standard_normal((n, r)))
            # Indefinite / oscillatory negative eigenvalues scaled by gamma^2
            signs = np.array([(-1.0) ** (k + 1) for k in range(r)])
            lam = signs * (gamma ** 2) * np.linspace(1.0, 0.5, r)
            K = (U * lam) @ U.T
            b = np.linspace(1.5, 2.2, n)
            alpha = [2] * n  # total degree 12 -> exact GH order = 7

            exact = exact_derivative_mpmath(K, b, alpha, dps=50)
            res = solve_quadrature_v4(
                K, b, alpha, rank=r, gh_order=7, use_saddle_whitening=False,
                compute_path_b=True, absorb_initial_diag=False,
            )
            err = rel_err(res["I0"], exact)
            assert res["min_quad_weight"] > 0.0
            assert err < 1e-12, f"Low-rank r={r}, gamma={gamma} failed: rel_err={err}"
            results.append({
                "r": r,
                "gamma": gamma,
                "rel_err": err,
                "min_quad_weight": res["min_quad_weight"],
                "sum_abs_quad_weight": res["sum_abs_quad_weight"],
                "rel_residual_fro": res["rel_residual_fro"],
                "elapsed_s": res["elapsed_s"],
            })

    return {"passed": True, "quadrature_positivity_checks": quad_checks, "cases": results}


# ---------------------------------------------------------------------------
# Benchmark Suite B & C (Red-Team 4): Dense Slow-Decay & Flat-Spectrum Indefinite GOE
# (n=8, alpha_i=2, rank=3) comparing v3 truncated vs v4.1 Path B vs v4.1 Path C
# ---------------------------------------------------------------------------

def make_dense_slow_decay(n: int, decay_p: float, scale: float, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    eigs = np.array([((-1.0) ** k) * scale / ((k + 1) ** decay_p) for k in range(n)])
    K = (Q * eigs) @ Q.T
    return 0.5 * (K + K.T)


def make_goe_matrix(n: int, scale: float, seed: int, rank_boost: float = 0.0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    G = rng.standard_normal((n, n))
    K = scale * (G + G.T) / math.sqrt(2.0 * n)
    if rank_boost > 0.0:
        Q, _ = np.linalg.qr(rng.standard_normal((n, 3)))
        lam = np.array([rank_boost, -0.8 * rank_boost, 0.6 * rank_boost])
        K = K + (Q * lam) @ Q.T
    return 0.5 * (K + K.T)


def run_red_team_4_dense_and_goe() -> Dict[str, Any]:
    n = 8
    alpha = [2] * n  # total degree 16 -> exact GH order = 9 (9^3 = 729 nodes for r=3)
    rank = 3

    benchmarks = [
        (
            "dense_slow_decay_p2.0",
            make_dense_slow_decay(n, decay_p=2.0, scale=0.8, seed=201),
            np.array([1.4, -1.2, 1.3, 1.1, -1.5, 1.2, -1.1, 1.3]),
            False,
        ),
        (
            "dense_slow_decay_p1.5",
            make_dense_slow_decay(n, decay_p=1.5, scale=0.75, seed=202),
            np.array([1.3, 1.1, -1.2, 1.4, -1.1, 1.3, 1.2, -1.3]),
            False,
        ),
        (
            "goe_indefinite_low_res",
            make_goe_matrix(n, scale=0.04, seed=401, rank_boost=1.0),
            np.array([1.2, -1.1, 1.3, -1.0, 1.1, -1.2, 1.0, 1.3]),
            False,
        ),
        (
            "goe_indefinite_mid_res",
            make_goe_matrix(n, scale=0.08, seed=402, rank_boost=0.9),
            np.array([1.2, -1.1, 1.3, -1.0, 1.1, -1.2, 1.0, 1.3]),
            False,
        ),
        (
            "goe_flat_strong_sign_problem",
            make_goe_matrix(n, scale=2.2, seed=708, rank_boost=0.0) - 0.8 * np.eye(n),
            np.array([0.8, -0.7, 0.9, -0.6, 0.7, -0.8, 0.6, -0.9]),
            True,  # Expect Path C SIGN_PROBLEM_CIRCUIT_BREAKER to trip
        ),
    ]

    records = []
    cb_tripped_on_strong_goe = False

    for name, K, b, expect_cb in benchmarks:
        exact = exact_derivative_mpmath(K, b, alpha, dps=50)

        # v3 baseline: rank-r truncation WITHOUT diag(E)==0 enforcement (standard A0 - K_r)
        # Note: in v3, diag(E_raw) was dropped into E_raw rather than absorbed into D!
        split_v3 = split_matrix_zero_diag_residual(K, rank=rank, zero_diag_enforce=False)
        t_v3 = time.perf_counter()
        res_v3_like = solve_quadrature_v4(
            np.diag(split_v3.d) + split_v3.K_r, b, alpha, rank=rank, gh_order=9,
            use_saddle_whitening=False, compute_path_b=False,
        )
        t_v3_elapsed = time.perf_counter() - t_v3
        err_v3 = rel_err(res_v3_like["I0"], exact)

        # v4.1 Path A (with diag(E)==0 absorption) + Path B (cavity Delta_1 + Delta_2)
        res_v4_b = solve_quadrature_v4(
            K, b, alpha, rank=rank, gh_order=9, use_saddle_whitening=False, compute_path_b=True
        )
        assert res_v4_b["diag_E_max_abs"] == 0.0
        err_v4_a = rel_err(res_v4_b["I0"], exact)
        err_v4_b = rel_err(res_v4_b["I_path_b"], exact)
        actual_rem_2 = abs(float(exact) - res_v4_b["I_path_b"])
        bound_2_valid = res_v4_b["bound_2_discrete"] >= actual_rem_2 * (1.0 - 1e-12)
        assert bound_2_valid, f"Discrete bound_2 violated on {name}"

        # v4.1 Path C: Student-t RQMC + cross-fitted optimal beta_hat CV + sign-problem CB
        res_v4_c = solve_path_c_rqmc(
            K, b, alpha, rank=rank, I0_exact=res_v4_b["I0"],
            n_replicates=16, n_qmc_pow2=11, df=7.0, t_scale=1.05,
            sign_threshold=0.05, rse_threshold=0.05, seed=2026,
        )
        err_v4_c = rel_err(res_v4_c["estimate"], exact)

        if expect_cb:
            assert res_v4_c["circuit_breaker_tripped"] and res_v4_c["status"] == "SIGN_PROBLEM_CIRCUIT_BREAKER", (
                f"Expected sign-problem circuit breaker to trip on {name}, "
                f"got avg_sign={res_v4_c['avg_sign']:.3e}, rse={res_v4_c['rse']:.3e}"
            )
            cb_tripped_on_strong_goe = True
        else:
            # On non-pathological dense/GOE cases, v4.1 Path B must substantially improve over v3
            assert err_v4_b < err_v3, f"Expected Path B ({err_v4_b:.3e}) < v3 ({err_v3:.3e}) on {name}"

        records.append({
            "name": name,
            "exact_50dps": mp.nstr(exact, 15),
            "v3_rel_residual_fro": split_v3.rel_residual_fro,
            "v4_rel_residual_fro": res_v4_b["rel_residual_fro"],
            "diag_E_max_abs": res_v4_b["diag_E_max_abs"],
            "v3_trunc_rel_err": err_v3,
            "v3_elapsed_s": t_v3_elapsed,
            "v4_path_a_rel_err": err_v4_a,
            "v4_path_b_rel_err": err_v4_b,
            "v4_path_b_improvement_factor": err_v3 / max(err_v4_b, 1e-16),
            "v4_path_b_bound2_rel": res_v4_b["bound_2_discrete"] / max(abs(float(exact)), 1e-300),
            "v4_path_b_bound2_valid": bound_2_valid,
            "v4_path_b_elapsed_s": res_v4_b["elapsed_s"],
            "v4_path_c_rel_err": err_v4_c,
            "v4_path_c_se_rel": res_v4_c["se"] / max(abs(float(exact)), 1e-300),
            "v4_path_c_beta_hat": res_v4_c["beta_hat"],
            "v4_path_c_corr_FG": res_v4_c["corr_FG"],
            "v4_path_c_vrf": res_v4_c["variance_reduction_factor"],
            "v4_path_c_avg_sign": res_v4_c["avg_sign"],
            "v4_path_c_rse": res_v4_c["rse"],
            "v4_path_c_ess_ratio": res_v4_c["ess_ratio"],
            "v4_path_c_cb_tripped": res_v4_c["circuit_breaker_tripped"],
            "v4_path_c_status": res_v4_c["status"],
            "v4_path_c_elapsed_s": res_v4_c["elapsed_s"],
        })

    assert cb_tripped_on_strong_goe
    return {"passed": True, "sign_problem_cb_verified": cb_tripped_on_strong_goe, "cases": records}


def main() -> None:
    t_start = time.perf_counter()
    env_threads = {
        k: os.environ.get(k, "UNSET")
        for k in [
            "OPENBLAS_NUM_THREADS",
            "OMP_NUM_THREADS",
            "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS",
            "NUMEXPR_NUM_THREADS",
        ]
    }

    rt1 = run_red_team_1()
    rt2 = run_red_team_2()
    rt3 = run_red_team_3()
    suite_lr = run_suite_low_rank_oscillation()
    rt4 = run_red_team_4_dense_and_goe()

    total_elapsed = time.perf_counter() - t_start
    payload = {
        "version": "v4.1",
        "single_thread_env": env_threads,
        "total_elapsed_s": total_elapsed,
        "all_red_team_passed": bool(rt1["passed"] and rt2["passed"] and rt3["passed"] and rt4["passed"] and suite_lr["passed"]),
        "red_team_1_complex_saddle_gate": rt1,
        "red_team_2_symmetric_double_saddle": rt2,
        "red_team_3_cavity_delta2_and_bound": rt3,
        "suite_low_rank_and_oscillation": suite_lr,
        "red_team_4_dense_and_goe": rt4,
    }

    with open("results.json", "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)

    print(f"[v4.1] ALL TESTS PASSED in {total_elapsed:.2f}s")
    print(f"  RT1a (n=1,b=1,K=-1,a=20): rel_err={rt1['case_1a_n1_b1_Kneg1_a20']['rel_err']:.2e}, probe H(5i)={rt1['case_1a_n1_b1_Kneg1_a20']['probe_z_5i_H_real']}")
    print(f"  RT1b (n=1,b=9,K=-1,a=20): rel_err={rt1['case_1b_n1_b9_Kneg1_a20_exact_z2_5i']['rel_err']:.2e}, z2*=5i rejected={rt1['case_1b_n1_b9_Kneg1_a20_exact_z2_5i']['z2_5i_detected_and_rejected']}")
    for k, v in rt2["cases"].items():
        print(f"  RT2 ({k}): v3_single={v['v3_legacy_single_saddle_rel_err']:.3e} -> v4_multi={v['v4_multi_saddle_rel_err']:.3e}")
    print(f"  RT3 (delta=0): cavity_rel_err={rt3['near_zero_delta2_tests'][-1]['cavity_rel_err']:.2e}, naive={rt3['near_zero_delta2_tests'][-1]['naive_rel_err']}, diag_E={rt3['diag_E_max_abs']}")
    for rec in rt4["cases"]:
        print(
            f"  RT4 ({rec['name']}): ||E||/||K||={rec['v4_rel_residual_fro']*100:.2f}% | "
            f"v3={rec['v3_trunc_rel_err']*100:.4f}% | "
            f"PathB={rec['v4_path_b_rel_err']*100:.4f}% ({rec['v4_path_b_improvement_factor']:.1f}x) | "
            f"PathC={rec['v4_path_c_rel_err']*100:.4f}% [sign={rec['v4_path_c_avg_sign']:.2e}, {rec['v4_path_c_status']}]"
        )


if __name__ == "__main__":
    main()
