"""
Reproducible Benchmark & Verification Suite for Structured Derivative Solvers (v3)
==================================================================================
Enforces single-threaded BLAS/OpenMP (OPENBLAS_NUM_THREADS=1) before importing NumPy.
Runs all v3 verification, hard regression assertions, 50-digit mpmath references,
automatic rank detection & posterior error certificate audits, honest failure-boundary
curves (r=1..4, strong oscillation, dense non-low-rank matrices), vectorized NumPy vs
native C++ (-O3 -march=native) kernel comparisons, and same-language bypass_mean /
end-to-end benchmarks, saving structured outputs to `results.json`.
"""

from __future__ import annotations

import os

# Enforce single-threaded BLAS/OpenMP for fair, deterministic timing comparisons
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

import json
import platform
import statistics
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, List, Sequence

import mpmath as mp
import numpy as np

from improved_algo import (
    MAX_EXACT_DP_STATES,
    adaptive_rank_hs_solver,
    bypass_mean_dense_numpy,
    bypass_mean_dense_pure_python,
    bypass_mean_structured_numpy,
    detect_symmetric_lowrank,
    get_cpp_library,
    hermite_exact_deriv_general,
    residue_dense_untruncated_baseline,
    residue_positive_rank1_solver,
    signed_lowrank_hs_solver,
)


# ---------------------------------------------------------------------------
# High-precision mpmath exact references (50-digit arithmetic)
# ---------------------------------------------------------------------------


def mpmath_hermite_exact_dp(
    alpha: Sequence[int], b: Sequence[float], K: np.ndarray, dps: int = 50
) -> mp.mpf:
    """
    Exact multivariate Hermite DP in 50-digit mpmath for ANY symmetric matrix K.
    Used as ground truth for dense / high-rank (r=1..4) small-to-moderate benchmarks.
    """
    mp.mp.dps = dps
    alpha_t = tuple(int(a) for a in alpha)
    n = len(alpha_t)
    b_m = [mp.mpf(float(x)) for x in b]
    K_m = [[mp.mpf(float(K[i, j])) for j in range(n)] for i in range(n)]

    dp: Dict[tuple, mp.mpf] = {(0,) * n: mp.mpf(1)}
    for idx in np.ndindex(tuple(a + 1 for a in alpha_t)):
        if sum(idx) == 0:
            continue
        k = next(i for i, v in enumerate(idx) if v > 0)
        idx_m1 = list(idx)
        idx_m1[k] -= 1
        val = b_m[k] * dp[tuple(idx_m1)]
        if idx_m1[k] > 0:
            idx_m2 = list(idx_m1)
            idx_m2[k] -= 1
            val += idx_m1[k] * K_m[k][k] * dp[tuple(idx_m2)]
        for j in range(n):
            if j != k and idx_m1[j] > 0:
                idx_mj = list(idx_m1)
                idx_mj[j] -= 1
                val += idx_m1[j] * K_m[k][j] * dp[tuple(idx_mj)]
        dp[idx] = val
    return dp[alpha_t]


def mpmath_residue_positive_rank1_ref(
    alpha, b, d, u, v, dps: int = 50
) -> mp.mpf:
    """
    Exact untruncated banded transfer contraction in 50-digit mpmath.
    Returns exact log(D(alpha)) as mp.mpf (so even values > 1e308 are exact).
    """
    mp.mp.dps = dps
    n = len(alpha)
    alpha_i = [int(a) for a in alpha]
    b_m = [mp.mpf(float(x)) for x in b]
    d_m = [mp.mpf(float(x)) for x in d]
    u_m = [mp.mpf(float(x)) for x in u]
    v_m = [mp.mpf(float(x)) for x in v]

    suffix = [0] * n
    for i in range(n - 2, -1, -1):
        suffix[i] = suffix[i + 1] + alpha_i[i + 1]

    S = sum(alpha_i)
    fact = [mp.mpf(1)] * (S + 1)
    for k in range(1, S + 1):
        fact[k] = fact[k - 1] * k
    inv_fact = [mp.mpf(1) / f for f in fact]

    p = [mp.mpf(1)]
    pref = 0

    for i in range(n):
        ai = alpha_i[i]
        pref += ai
        cap_k = min(pref, suffix[i])
        h = [mp.mpf(0)] * (ai + 1)
        h[0] = mp.mpf(1)
        if ai >= 1:
            h[1] = b_m[i]
        for t in range(2, ai + 1):
            h[t] = (b_m[i] * h[t - 1] + d_m[i] * h[t - 2]) / t

        v_pow = [mp.mpf(1)] * (ai + 1)
        u_pow = [mp.mpf(1)] * (ai + 1)
        for m in range(1, ai + 1):
            v_pow[m] = v_pow[m - 1] * v_m[i] / m
            u_pow[m] = u_pow[m - 1] * u_m[i] / m

        q_max = min(cap_k, len(p) - 1)
        B = [[mp.mpf(0)] * (ai + 1) for _ in range(q_max + 1)]
        for q in range(q_max + 1):
            inv_qf = inv_fact[q]
            m_lim = min(ai, len(p) - 1 - q)
            F_q = [
                fact[q + m] * inv_qf * v_pow[m] * p[q + m]
                for m in range(m_lim + 1)
            ]
            B_q = B[q]
            for s in range(ai + 1):
                acc = mp.mpf(0)
                lim = s if s <= m_lim else m_lim
                for m in range(lim + 1):
                    acc += F_q[m] * h[s - m]
                B_q[s] = acc

        k_lim = 0 if i == n - 1 else cap_k
        p_new = [mp.mpf(0)] * (k_lim + 1)
        for k in range(k_lim + 1):
            acc = mp.mpf(0)
            r_lo = max(0, k - q_max)
            r_hi = min(ai, k)
            for r in range(r_lo, r_hi + 1):
                acc += u_pow[r] * B[k - r][ai - r]
            p_new[k] = acc
        p = p_new

    log_fact_sum = sum(mp.log(fact[a]) for a in alpha_i)
    return mp.log(p[0]) + log_fact_sum


def mpmath_signed_lowrank_ref(alpha, b, d, W, signs, dps: int = 50) -> mp.mpf:
    """Exact polynomial-moment contraction in 50-digit mpmath for R in {1, 2}."""
    mp.mp.dps = dps
    alpha_i = [int(a) for a in alpha]
    R, n = W.shape
    assert R in (1, 2)

    if R == 1:
        prod = [mp.mpf(1)]
        for i in range(n):
            bi, di, wi = mp.mpf(float(b[i])), mp.mpf(float(d[i])), mp.mpf(float(W[0, i]))
            p0 = [mp.mpf(1)]
            p1 = [bi, wi]
            if alpha_i[i] == 0:
                pi = p0
            elif alpha_i[i] == 1:
                pi = p1
            else:
                for k in range(2, alpha_i[i] + 1):
                    p2 = [mp.mpf(0)] * (len(p1) + 1)
                    for j, c in enumerate(p1):
                        p2[j] += bi * c
                        p2[j + 1] += wi * c
                    for j, c in enumerate(p0):
                        p2[j] += (k - 1) * di * c
                    p0, p1 = p1, p2
                pi = p1
            nxt = [mp.mpf(0)] * (len(prod) + len(pi) - 1)
            for j1, c1 in enumerate(prod):
                for j2, c2 in enumerate(pi):
                    nxt[j1 + j2] += c1 * c2
            prod = nxt
        total = mp.mpf(0)
        dfact = mp.mpf(1)
        sp = mp.mpf(1)
        s0 = mp.mpf(float(signs[0]))
        for k in range(0, len(prod), 2):
            if k > 0:
                dfact *= k - 1
                sp *= s0
            total += prod[k] * sp * dfact
        return total

    # R == 2
    prod_d = {(0, 0): mp.mpf(1)}
    for i in range(n):
        bi = mp.mpf(float(b[i]))
        di = mp.mpf(float(d[i]))
        w0 = mp.mpf(float(W[0, i]))
        w1 = mp.mpf(float(W[1, i]))
        p0 = {(0, 0): mp.mpf(1)}
        p1 = {(0, 0): bi, (1, 0): w0, (0, 1): w1}
        if alpha_i[i] == 0:
            pi = p0
        elif alpha_i[i] == 1:
            pi = p1
        else:
            for k in range(2, alpha_i[i] + 1):
                p2: Dict[tuple, mp.mpf] = {}
                for (e1, e2), c in p1.items():
                    p2[(e1, e2)] = p2.get((e1, e2), mp.mpf(0)) + bi * c
                    p2[(e1 + 1, e2)] = p2.get((e1 + 1, e2), mp.mpf(0)) + w0 * c
                    p2[(e1, e2 + 1)] = p2.get((e1, e2 + 1), mp.mpf(0)) + w1 * c
                for (e1, e2), c in p0.items():
                    p2[(e1, e2)] = p2.get((e1, e2), mp.mpf(0)) + (k - 1) * di * c
                p0, p1 = p1, p2
            pi = p1
        nxt_d: Dict[tuple, mp.mpf] = {}
        for (a1, a2), c1 in prod_d.items():
            for (b1, b2), c2 in pi.items():
                key = (a1 + b1, a2 + b2)
                nxt_d[key] = nxt_d.get(key, mp.mpf(0)) + c1 * c2
        prod_d = nxt_d

    max_e = sum(alpha_i)
    mom = [mp.mpf(0)] * (max_e + 1)
    mom[0] = mp.mpf(1)
    for k in range(2, max_e + 1, 2):
        mom[k] = mom[k - 2] * (k - 1)
    s0, s1 = mp.mpf(float(signs[0])), mp.mpf(float(signs[1]))
    total = mp.mpf(0)
    for (e1, e2), c in prod_d.items():
        if e1 % 2 == 0 and e2 % 2 == 0:
            total += c * (s0 ** (e1 // 2)) * mom[e1] * (s1 ** (e2 // 2)) * mom[e2]
    return total


def _mp_rel_err(res_sign: int, res_log_abs: float, ref_mp: mp.mpf) -> float:
    est_mp = mp.mpf(res_sign) * mp.exp(mp.mpf(res_log_abs)) if res_sign != 0 else mp.mpf(0)
    return float(abs(est_mp - ref_mp) / abs(ref_mp))


def median_time_ms(fn, repeats: int = 5, warmup: int = 2) -> float:
    for _ in range(warmup):
        fn()
    times = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        t1 = time.perf_counter()
        times.append((t1 - t0) * 1e3)
    return float(statistics.median(times))


# ---------------------------------------------------------------------------
# Suite 1: Exactness, Circuit Breaker & Hard Regression Assertions
# ---------------------------------------------------------------------------


def run_suite1_exactness_and_regressions() -> Dict[str, Any]:
    rng = np.random.default_rng(2026)
    results: Dict[str, Any] = {
        "small_exact_checks": [],
        "circuit_breaker": {},
        "regression_hard_assertions": {},
    }

    # 1a. Positive rank-1 semiseparable (NumPy & C++) vs exact Hermite DP
    for n, alpha in [(5, [3, 4, 3, 2, 3]), (6, [3, 3, 3, 3, 3, 3])]:
        b = rng.uniform(0.5, 1.8, n)
        d = rng.uniform(0.3, 1.2, n)
        u = rng.uniform(0.2, 0.9, n)
        v = rng.uniform(0.2, 0.9, n)
        K = np.diag(d) + np.triu(np.outer(u, v), 1) + np.tril(np.outer(v, u), -1)
        exact = hermite_exact_deriv_general(alpha, b, K)
        res_np = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy")
        res_cpp = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp")
        rel_np = abs(res_np.value - exact) / abs(exact)
        rel_cpp = abs(res_cpp.value - exact) / abs(exact)
        assert rel_np < 1e-13 and rel_cpp < 1e-13
        results["small_exact_checks"].append(
            {
                "case": f"positive_rank1_n{n}_S{sum(alpha)}",
                "n": n,
                "alpha": alpha,
                "exact_dp": exact,
                "rel_err_numpy": rel_np,
                "rel_err_cpp": rel_cpp,
            }
        )

    # 1b. Signed low-rank (pre-factored & auto-detected from K) vs exact Hermite DP
    for n, alpha, R, signs in [
        (5, [3, 3, 3, 3, 3], 1, [-1.0]),
        (5, [3, 4, 3, 2, 3], 2, [1.0, -1.0]),
        (6, [3, 3, 3, 3, 3, 3], 2, [1.0, -1.0]),
    ]:
        b = rng.uniform(0.5, 1.5, n)
        d = rng.uniform(0.8, 1.5, n)
        W = rng.uniform(0.15, 0.35, (R, n))
        K = np.diag(d) + sum(signs[r] * np.outer(W[r], W[r]) for r in range(R))
        exact = hermite_exact_deriv_general(alpha, b, K)
        res_np = signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="numpy")
        res_cpp = signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="cpp")
        res_auto = adaptive_rank_hs_solver(alpha, b, K, max_rank=4, backend="cpp")
        rel_np = abs(res_np.value - exact) / abs(exact)
        rel_cpp = abs(res_cpp.value - exact) / abs(exact)
        rel_auto = abs(res_auto.value - exact) / abs(exact)
        assert rel_np < 1e-13 and rel_cpp < 1e-13 and rel_auto < 1e-11
        results["small_exact_checks"].append(
            {
                "case": f"signed_lowrank_n{n}_S{sum(alpha)}_R{R}",
                "n": n,
                "alpha": alpha,
                "signs": signs,
                "exact_dp": exact,
                "rel_err_numpy": rel_np,
                "rel_err_cpp": rel_cpp,
                "rel_err_auto_rank": rel_auto,
                "detected_rank": res_auto.details["rank_detection"]["detected_rank"],
                "cert_total_err_bound": res_auto.details["error_certificate"]["total_err_bound"],
            }
        )

    # 1c. Circuit breaker check
    t0 = time.perf_counter()
    raised = False
    msg = ""
    try:
        hermite_exact_deriv_general([5] * 8, np.ones(8), np.eye(8))
    except ValueError as exc:
        raised = True
        msg = str(exc)
    dt_ms = (time.perf_counter() - t0) * 1e3
    assert raised
    results["circuit_breaker"] = {
        "max_states": MAX_EXACT_DP_STATES,
        "test_shape": [5] * 8,
        "test_states": 6**8,
        "raised_value_error": raised,
        "error_message": msg,
        "rejection_time_ms": dt_ms,
    }

    # 1d. Explicit v3 Hard Regression Assertions
    # (i) Poisson lambda=2000 zero underflow & err < 1e-12
    rng_p = np.random.default_rng(7701)
    alpha_p = np.full(10, 20, dtype=int)
    b_p = np.full(10, 2000.0) + rng_p.uniform(0.0, 5.0, 10)
    d_p = rng_p.uniform(0.5, 2.0, 10)
    u_p = rng_p.uniform(0.1, 0.5, 10)
    v_p = rng_p.uniform(0.1, 0.5, 10)
    ref_p = mpmath_residue_positive_rank1_ref(alpha_p, b_p, d_p, u_p, v_p, dps=50)
    p_np = residue_positive_rank1_solver(alpha_p, b_p, d_p, u_p, v_p, use_window=True, backend="numpy")
    p_cpp = residue_positive_rank1_solver(alpha_p, b_p, d_p, u_p, v_p, use_window=True, backend="cpp")
    p_err_np = float(abs(mp.expm1(mp.mpf(p_np.log_abs) - ref_p)))
    p_err_cpp = float(abs(mp.expm1(mp.mpf(p_cpp.log_abs) - ref_p)))
    assert np.isfinite(p_np.log_abs) and np.isfinite(p_cpp.log_abs)
    assert p_err_np < 1e-12 and p_err_cpp < 1e-12

    # (ii) Positive rank-1 (n=10, alpha_i=30) err < 1e-12
    rng_h = np.random.default_rng(7702)
    alpha_h = np.full(10, 30, dtype=int)
    b_h = rng_h.uniform(0.5, 2.0, 10)
    d_h = rng_h.uniform(0.2, 1.0, 10)
    u_h = rng_h.uniform(0.2, 0.8, 10)
    v_h = rng_h.uniform(0.2, 0.8, 10)
    ref_h = mpmath_residue_positive_rank1_ref(alpha_h, b_h, d_h, u_h, v_h, dps=50)
    h_np = residue_positive_rank1_solver(alpha_h, b_h, d_h, u_h, v_h, use_window=True, backend="numpy")
    h_cpp = residue_positive_rank1_solver(alpha_h, b_h, d_h, u_h, v_h, use_window=True, backend="cpp")
    h_err_np = float(abs(mp.expm1(mp.mpf(h_np.log_abs) - ref_h)))
    h_err_cpp = float(abs(mp.expm1(mp.mpf(h_cpp.log_abs) - ref_h)))
    assert h_err_np < 1e-12 and h_err_cpp < 1e-12

    # (iii) Signed high-order 1.10e12-state problem (n=10, alpha_i=15, R=1, [-1])
    #       err < 1e-12 AND valid posterior error certificate
    rng_s = np.random.default_rng(123)
    # Advance to same seed state or direct draw
    alpha_s = np.full(10, 15, dtype=int)
    b_s = rng_s.uniform(0.5, 1.5, 10)
    d_s = rng_s.uniform(0.8, 1.5, 10)
    W_s = rng_s.uniform(0.15, 0.35, (1, 10))
    K_s = np.diag(d_s) - np.outer(W_s[0], W_s[0])
    ref_s = mpmath_signed_lowrank_ref(alpha_s, b_s, d_s, W_s, [-1.0], dps=50)
    ref_s_sgn = 1 if ref_s > 0 else -1

    s_np = signed_lowrank_hs_solver(alpha_s, b_s, d_s, W_s, [-1.0], backend="numpy")
    s_cpp = signed_lowrank_hs_solver(alpha_s, b_s, d_s, W_s, [-1.0], backend="cpp")
    s_auto = adaptive_rank_hs_solver(alpha_s, b_s, K_s, max_rank=4, backend="cpp")

    s_err_np = _mp_rel_err(s_np.sign, s_np.log_abs, ref_s)
    s_err_cpp = _mp_rel_err(s_cpp.sign, s_cpp.log_abs, ref_s)
    s_err_auto = _mp_rel_err(s_auto.sign, s_auto.log_abs, ref_s)

    cert_cpp = s_cpp.details["error_certificate"]
    cert_auto = s_auto.details["error_certificate"]

    assert s_np.sign == ref_s_sgn and s_err_np < 1e-12
    assert s_cpp.sign == ref_s_sgn and s_err_cpp < 1e-12
    assert s_auto.sign == ref_s_sgn and s_err_auto < 1e-12
    assert cert_cpp["certified"] and cert_cpp["total_err_bound"] >= s_err_cpp
    assert cert_auto["certified"] and cert_auto["total_err_bound"] >= s_err_auto

    results["regression_hard_assertions"] = {
        "poisson_lambda_2000": {
            "passed": True,
            "float64_exp_minus_2000": float(np.exp(-2000.0)),
            "log_abs": p_cpp.log_abs,
            "rel_err_numpy": p_err_np,
            "rel_err_cpp": p_err_cpp,
        },
        "positive_n10_a30": {
            "passed": True,
            "total_order_S": 300,
            "log_abs": h_cpp.log_abs,
            "rel_err_numpy": h_err_np,
            "rel_err_cpp": h_err_cpp,
        },
        "signed_1p10e12_states": {
            "passed": True,
            "brute_force_states": 16**10,
            "sign": s_cpp.sign,
            "log_abs": s_cpp.log_abs,
            "rel_err_numpy": s_err_np,
            "rel_err_cpp": s_err_cpp,
            "rel_err_auto_rank_cpp": s_err_auto,
            "cert_bound_cpp": cert_cpp["total_err_bound"],
            "cert_bound_auto_rank_cpp": cert_auto["total_err_bound"],
            "cert_covers_true_err": bool(
                cert_cpp["total_err_bound"] >= s_err_cpp
                and cert_auto["total_err_bound"] >= s_err_auto
            ),
        },
    }
    return results


# ---------------------------------------------------------------------------
# Suite 2: Core Positive Residue — Vectorized NumPy vs C++ -O3 vs Dense
# ---------------------------------------------------------------------------


def run_suite2_positive_residue() -> Dict[str, Any]:
    rng = np.random.default_rng(77)
    results: Dict[str, Any] = {
        "high_order_mpmath_checks": [],
        "large_mean_poisson_stress": [],
        "scaling_vs_dense_and_cpp": [],
    }

    for n, a_val, do_mpmath in [(10, 25, True), (10, 30, True), (20, 25, False)]:
        alpha = np.full(n, a_val, dtype=int)
        b = rng.uniform(0.5, 2.0, n)
        d = rng.uniform(0.2, 1.0, n)
        u = rng.uniform(0.2, 0.8, n)
        v = rng.uniform(0.2, 0.8, n)

        res_full = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=False, backend="numpy")
        res_win_np = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy")
        res_win_cpp = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp")

        t_full_np = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=False, backend="numpy"),
            repeats=5,
        )
        t_win_np = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy"),
            repeats=5,
        )
        t_win_cpp = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp"),
            repeats=7,
        )

        entry: Dict[str, Any] = {
            "n": n,
            "alpha_i": a_val,
            "total_order_S": int(n * a_val),
            "log_abs_numpy": res_win_np.log_abs,
            "log_abs_cpp": res_win_cpp.log_abs,
            "abs_log_diff_win_vs_full": abs(res_win_np.log_abs - res_full.log_abs),
            "abs_log_diff_cpp_vs_numpy": abs(res_win_cpp.log_abs - res_win_np.log_abs),
            "max_window_width": res_win_cpp.details["max_window_width"],
            "full_cap_width": res_win_cpp.details["full_cap_width"],
            "time_banded_full_numpy_ms": t_full_np,
            "time_adaptive_numpy_ms": t_win_np,
            "time_adaptive_cpp_ms": t_win_cpp,
            "cpp_vs_numpy_speedup": t_win_np / t_win_cpp,
        }
        if do_mpmath:
            ref_log = mpmath_residue_positive_rank1_ref(alpha, b, d, u, v, dps=50)
            rel_np = float(abs(mp.expm1(mp.mpf(res_win_np.log_abs) - ref_log)))
            rel_cpp = float(abs(mp.expm1(mp.mpf(res_win_cpp.log_abs) - ref_log)))
            assert rel_np < 1e-12 and rel_cpp < 1e-12
            entry["mpmath_50dps_log_abs"] = float(ref_log)
            entry["rel_err_numpy_vs_mpmath"] = rel_np
            entry["rel_err_cpp_vs_mpmath"] = rel_cpp
        results["high_order_mpmath_checks"].append(entry)

    # Large-mean Poisson stress test (lambda >= 750)
    for lam in [750.0, 1000.0, 2000.0]:
        n = 10
        alpha = np.full(n, 20, dtype=int)
        b = np.full(n, lam, dtype=np.float64) + rng.uniform(0.0, 5.0, n)
        d = rng.uniform(0.5, 2.0, n)
        u = rng.uniform(0.1, 0.5, n)
        v = rng.uniform(0.1, 0.5, n)

        t_np = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy"),
            repeats=5,
        )
        t_cpp = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp"),
            repeats=7,
        )
        res_np = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy")
        res_cpp = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp")
        ref_log = mpmath_residue_positive_rank1_ref(alpha, b, d, u, v, dps=50)
        rel_np = float(abs(mp.expm1(mp.mpf(res_np.log_abs) - ref_log)))
        rel_cpp = float(abs(mp.expm1(mp.mpf(res_cpp.log_abs) - ref_log)))
        assert np.isfinite(res_np.log_abs) and np.isfinite(res_cpp.log_abs)
        assert rel_np < 1e-12 and rel_cpp < 1e-12

        results["large_mean_poisson_stress"].append(
            {
                "lambda": lam,
                "float64_exp_minus_lambda": float(np.exp(-lam)),
                "n": n,
                "alpha_i": 20,
                "log_abs": res_cpp.log_abs,
                "mpmath_50dps_log_abs": float(ref_log),
                "rel_err_numpy_vs_mpmath": rel_np,
                "rel_err_cpp_vs_mpmath": rel_cpp,
                "max_window_width": res_cpp.details["max_window_width"],
                "full_cap_width": res_cpp.details["full_cap_width"],
                "time_numpy_ms": t_np,
                "time_cpp_ms": t_cpp,
                "cpp_vs_numpy_speedup": t_np / t_cpp,
            }
        )

    # Scaling: Dense O(n S^3) NumPy vs Vectorized Adaptive NumPy vs C++ -O3 Adaptive
    for a_val in [10, 15, 20, 25, 30]:
        n = 10
        alpha = np.full(n, a_val, dtype=int)
        b = rng.uniform(0.5, 2.0, n)
        d = rng.uniform(0.2, 1.0, n)
        u = rng.uniform(0.2, 0.8, n)
        v = rng.uniform(0.2, 0.8, n)
        reps_dense = 3 if a_val <= 20 else 2
        t_dense = median_time_ms(
            lambda: residue_dense_untruncated_baseline(alpha, b, d, u, v),
            repeats=reps_dense,
            warmup=1,
        )
        t_np = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy"),
            repeats=5,
            warmup=2,
        )
        t_cpp = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp"),
            repeats=7,
            warmup=2,
        )
        res_d = residue_dense_untruncated_baseline(alpha, b, d, u, v)
        res_c = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp")
        rel_diff = float(abs(np.expm1(res_c.log_abs - res_d.log_abs)))
        assert rel_diff < 1e-12
        results["scaling_vs_dense_and_cpp"].append(
            {
                "n": n,
                "alpha_i": a_val,
                "total_order_S": int(n * a_val),
                "dense_O_nS3_numpy_ms": t_dense,
                "adaptive_numpy_ms": t_np,
                "adaptive_cpp_O3_ms": t_cpp,
                "same_lang_numpy_speedup": t_dense / t_np,
                "cpp_vs_numpy_adaptive_speedup": t_np / t_cpp,
                "cpp_vs_dense_speedup": t_dense / t_cpp,
                "max_window_width": res_c.details["max_window_width"],
                "full_cap_width": res_c.details["full_cap_width"],
                "rel_diff": rel_diff,
            }
        )
    return results


# ---------------------------------------------------------------------------
# Suite 3: Automatic Rank Detection + Adaptive HS + Error Cert + C++ -O3
# ---------------------------------------------------------------------------


def run_suite3_adaptive_hs_and_cpp() -> Dict[str, Any]:
    rng = np.random.default_rng(123)
    results: Dict[str, Any] = {
        "auto_rank_detection_audit": [],
        "signed_lowrank_numpy_vs_cpp": [],
        "quad_rule_trapz_vs_de": [],
    }

    # 3a. Automatic rank detection across diverse symmetric matrices
    detect_cases = [
        ("pure_diagonal_n10_r0", 10, 0, [], "diag"),
        ("pure_lowrank_n10_r2", 10, 2, [1.0, -1.0], "zero_diag"),
        ("uniform_diag_psd_n10_r2", 10, 2, [1.0, 1.0], "uniform_diag"),
        ("nonuniform_diag_neg_n10_r1", 10, 1, [-1.0], "general_diag"),
        ("nonuniform_diag_mixed_n10_r2", 10, 2, [1.0, -1.0], "general_diag"),
        ("nonuniform_diag_mixed_n10_r3", 10, 3, [1.0, -1.0, 1.0], "general_diag"),
        ("nonuniform_diag_mixed_n12_r4", 12, 4, [1.0, -1.0, 1.0, -1.0], "general_diag"),
    ]
    for label, n, R_true, signs_true, mode in detect_cases:
        if mode == "diag":
            K = np.diag(rng.uniform(0.5, 2.0, n))
        elif mode == "zero_diag":
            W = rng.uniform(-0.5, 0.5, (R_true, n))
            K = sum(signs_true[r] * np.outer(W[r], W[r]) for r in range(R_true))
        elif mode == "uniform_diag":
            W = rng.uniform(-0.5, 0.5, (R_true, n))
            K = 1.2 * np.eye(n) + sum(signs_true[r] * np.outer(W[r], W[r]) for r in range(R_true))
        else:
            d = rng.uniform(0.5, 2.0, n)
            W = rng.uniform(-0.45, 0.45, (R_true, n))
            K = np.diag(d) + sum(signs_true[r] * np.outer(W[r], W[r]) for r in range(R_true))

        t0 = time.perf_counter()
        dec = detect_symmetric_lowrank(K, tol=1e-12, max_rank=4)
        dt_ms = (time.perf_counter() - t0) * 1e3
        assert dec.rank == R_true and dec.rel_fro_err < 1e-12, (
            f"Rank detection failed on {label}: got r={dec.rank}, err={dec.rel_fro_err}"
        )
        results["auto_rank_detection_audit"].append(
            {
                "case": label,
                "n": n,
                "true_rank": R_true,
                "detected_rank": dec.rank,
                "n_pos": dec.n_pos,
                "n_neg": dec.n_neg,
                "detector_method": dec.detector_method,
                "rel_fro_err": dec.rel_fro_err,
                "detect_time_ms": dt_ms,
            }
        )

    # 3b. Signed low-rank HS: Vectorized NumPy vs C++ -O3 vs Auto-Rank vs 50-digit mpmath
    rng_hs = np.random.default_rng(123)
    cases = [
        (8, 5, 1, [-1.0], "jump_neg_rank1_n8_a5"),
        (8, 5, 2, [1.0, -1.0], "mixed_rank2_n8_a5"),
        (10, 10, 1, [-1.0], "jump_neg_rank1_n10_a10"),
        (10, 10, 2, [1.0, -1.0], "mixed_rank2_n10_a10"),
        (10, 15, 1, [-1.0], "jump_neg_rank1_n10_a15"),
    ]
    for n, a_val, R, signs, label in cases:
        alpha = np.full(n, a_val, dtype=int)
        b = rng_hs.uniform(0.5, 1.5, n)
        d = rng_hs.uniform(0.8, 1.5, n)
        W = rng_hs.uniform(0.15, 0.35, (R, n))
        K = np.diag(d) + sum(signs[r] * np.outer(W[r], W[r]) for r in range(R))

        res_np = signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="numpy")
        res_cpp = signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="cpp")
        res_auto = adaptive_rank_hs_solver(alpha, b, K, max_rank=4, backend="cpp")

        t_np = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="numpy"),
            repeats=7,
            warmup=2,
        )
        t_cpp = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="cpp"),
            repeats=7,
            warmup=2,
        )
        t_auto = median_time_ms(
            lambda: adaptive_rank_hs_solver(alpha, b, K, max_rank=4, backend="cpp"),
            repeats=5,
            warmup=1,
        )

        ref = mpmath_signed_lowrank_ref(alpha, b, d, W, signs, dps=50)
        ref_sgn = 1 if ref > 0 else (-1 if ref < 0 else 0)
        err_np = _mp_rel_err(res_np.sign, res_np.log_abs, ref)
        err_cpp = _mp_rel_err(res_cpp.sign, res_cpp.log_abs, ref)
        err_auto = _mp_rel_err(res_auto.sign, res_auto.log_abs, ref)
        cert_cpp = res_cpp.details["error_certificate"]
        cert_auto = res_auto.details["error_certificate"]

        assert res_np.sign == ref_sgn and err_np < 1e-12
        assert res_cpp.sign == ref_sgn and err_cpp < 1e-12
        assert res_auto.sign == ref_sgn and err_auto < 1e-12

        brute_states = (a_val + 1) ** n
        results["signed_lowrank_numpy_vs_cpp"].append(
            {
                "case": label,
                "n": n,
                "alpha_i": a_val,
                "total_order_S": int(n * a_val),
                "rank_R": R,
                "signs": signs,
                "brute_force_dp_states": brute_states,
                "method": res_cpp.method,
                "n_quad_points": res_cpp.details["n_quad_points"],
                "cond_ratio": res_cpp.details["cond_ratio"],
                "time_numpy_ms": t_np,
                "time_cpp_ms": t_cpp,
                "time_auto_rank_cpp_ms": t_auto,
                "cpp_vs_numpy_speedup": t_np / t_cpp,
                "sign": res_cpp.sign,
                "log_abs": res_cpp.log_abs,
                "rel_err_numpy": err_np,
                "rel_err_cpp": err_cpp,
                "rel_err_auto_rank": err_auto,
                "cert_bound_cpp": cert_cpp["total_err_bound"],
                "cert_bound_auto_rank": cert_auto["total_err_bound"],
                "cert_covers_true_err": bool(cert_cpp["total_err_bound"] >= err_cpp),
                "refinement_levels": cert_cpp["refinement_levels"],
            }
        )

        # 3c. Compare shifted trapz vs DE (sinh-sinh) on the 1.10e12-state case
        if label == "jump_neg_rank1_n10_a15":
            for qrule in ["trapz", "de"]:
                r_q = signed_lowrank_hs_solver(
                    alpha, b, d, W, signs, backend="cpp", quad_rule=qrule
                )
                t_q = median_time_ms(
                    lambda: signed_lowrank_hs_solver(
                        alpha, b, d, W, signs, backend="cpp", quad_rule=qrule
                    ),
                    repeats=7,
                    warmup=2,
                )
                e_q = _mp_rel_err(r_q.sign, r_q.log_abs, ref)
                c_q = r_q.details["error_certificate"]
                results["quad_rule_trapz_vs_de"].append(
                    {
                        "case": label,
                        "quad_rule": qrule,
                        "n_quad_points": r_q.details["n_quad_points"],
                        "refinement_levels": c_q["refinement_levels"],
                        "cond_ratio": r_q.details["cond_ratio"],
                        "time_cpp_ms": t_q,
                        "rel_err_vs_mpmath": e_q,
                        "cert_total_err_bound": c_q["total_err_bound"],
                        "cert_covers_true_err": bool(c_q["total_err_bound"] >= e_q),
                    }
                )

    return results


# ---------------------------------------------------------------------------
# Suite 4: Honest Failure Boundaries — Rank r=1..4, Strong Oscillation & Dense
# ---------------------------------------------------------------------------


def run_suite4_failure_boundaries() -> Dict[str, Any]:
    rng = np.random.default_rng(404)
    results: Dict[str, Any] = {
        "rank_ceiling_r1_to_r4": [],
        "strong_oscillation_stress": [],
        "dense_degradation_curves": {},
    }

    # 4a. Practical rank ceiling r = 1, 2, 3, 4 on (n=6, alpha_i=3) with 50-digit mpmath DP
    #     and scaling on (n=8, alpha_i=4)
    n_small, a_small = 6, 3
    alpha_small = np.full(n_small, a_small, dtype=int)
    b_small = rng.uniform(0.6, 1.4, n_small)
    d_small = rng.uniform(0.9, 1.5, n_small)
    signs_map = {1: [-1.0], 2: [1.0, -1.0], 3: [1.0, -1.0, 1.0], 4: [1.0, -1.0, 1.0, -1.0]}

    for r in [1, 2, 3, 4]:
        signs = signs_map[r]
        W = rng.uniform(0.12, 0.28, (r, n_small))
        K = np.diag(d_small) + sum(signs[k] * np.outer(W[k], W[k]) for k in range(r))
        ref_mp = mpmath_hermite_exact_dp(alpha_small, b_small, K, dps=50)

        res_np = signed_lowrank_hs_solver(alpha_small, b_small, d_small, W, signs, backend="numpy")
        res_cpp = signed_lowrank_hs_solver(alpha_small, b_small, d_small, W, signs, backend="cpp")
        t_np = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha_small, b_small, d_small, W, signs, backend="numpy"),
            repeats=5 if r <= 3 else 2,
            warmup=1,
        )
        t_cpp = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha_small, b_small, d_small, W, signs, backend="cpp"),
            repeats=5 if r <= 3 else 3,
            warmup=1,
        )
        err_cpp = _mp_rel_err(res_cpp.sign, res_cpp.log_abs, ref_mp)
        cert = res_cpp.details["error_certificate"]
        results["rank_ceiling_r1_to_r4"].append(
            {
                "regime": "exact_mpmath_n6_a3",
                "n": n_small,
                "alpha_i": a_small,
                "total_order_S": n_small * a_small,
                "rank_r": r,
                "signs": signs,
                "n_quad_points": res_cpp.details["n_quad_points"],
                "cond_ratio": res_cpp.details["cond_ratio"],
                "time_numpy_ms": t_np,
                "time_cpp_ms": t_cpp,
                "cpp_vs_numpy_speedup": t_np / t_cpp,
                "rel_err_vs_mpmath": err_cpp,
                "cert_total_err_bound": cert["total_err_bound"],
                "certified": cert["certified"],
            }
        )

    # Also measure r=1..4 cost scaling at (n=8, alpha_i=4, S=32) to show Q = M^r wall
    n_med, a_med = 8, 4
    alpha_med = np.full(n_med, a_med, dtype=int)
    b_med = rng.uniform(0.6, 1.4, n_med)
    d_med = rng.uniform(0.9, 1.5, n_med)
    for r in [1, 2, 3, 4]:
        signs = signs_map[r]
        W = rng.uniform(0.10, 0.25, (r, n_med))
        res_cpp = signed_lowrank_hs_solver(alpha_med, b_med, d_med, W, signs, backend="cpp")
        t_np = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha_med, b_med, d_med, W, signs, backend="numpy"),
            repeats=5 if r <= 3 else 1,
            warmup=1 if r <= 3 else 0,
        )
        t_cpp = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha_med, b_med, d_med, W, signs, backend="cpp"),
            repeats=5 if r <= 3 else 2,
            warmup=1,
        )
        cert = res_cpp.details["error_certificate"]
        results["rank_ceiling_r1_to_r4"].append(
            {
                "regime": "scaling_n8_a4",
                "n": n_med,
                "alpha_i": a_med,
                "total_order_S": n_med * a_med,
                "rank_r": r,
                "signs": signs,
                "n_quad_points": res_cpp.details["n_quad_points"],
                "cond_ratio": res_cpp.details["cond_ratio"],
                "time_numpy_ms": t_np,
                "time_cpp_ms": t_cpp,
                "cpp_vs_numpy_speedup": t_np / t_cpp,
                "rel_err_vs_mpmath": None,
                "cert_total_err_bound": cert["total_err_bound"],
                "certified": cert["certified"],
            }
        )

    # 4b. Strong Oscillation Stress & Adaptive Refinement Boundary (n=10, alpha_i=10, R=1, [-1])
    rng_osc = np.random.default_rng(202607)
    n_osc, a_osc = 10, 10
    alpha_osc = np.full(n_osc, a_osc, dtype=int)
    b_osc = rng_osc.uniform(0.4, 1.2, n_osc)
    d_osc = rng_osc.uniform(0.6, 1.2, n_osc)
    w_base = rng_osc.uniform(0.25, 0.55, (1, n_osc))

    for gamma in [0.4, 0.8, 1.2, 1.8, 2.5, 3.5]:
        W_g = np.sqrt(gamma) * w_base
        ref_mp = mpmath_signed_lowrank_ref(alpha_osc, b_osc, d_osc, W_g, [-1.0], dps=50)

        # Tier-1 pure GH (disable shift by huge cond_threshold)
        r_gh = signed_lowrank_hs_solver(
            alpha_osc, b_osc, d_osc, W_g, [-1.0], cond_threshold=1e300, backend="cpp"
        )
        err_gh = _mp_rel_err(r_gh.sign, r_gh.log_abs, ref_mp)

        # Tier-2 saddlepoint-shifted + adaptive refinement
        r_ad = signed_lowrank_hs_solver(
            alpha_osc, b_osc, d_osc, W_g, [-1.0], cond_threshold=200.0, backend="cpp", max_refinements=3
        )
        err_ad = _mp_rel_err(r_ad.sign, r_ad.log_abs, ref_mp)
        cert_ad = r_ad.details["error_certificate"]

        results["strong_oscillation_stress"].append(
            {
                "gamma": gamma,
                "gh_cond_ratio": r_gh.details["cond_ratio"],
                "gh_rel_err": err_gh,
                "adaptive_method": r_ad.method,
                "adaptive_n_quad_points": r_ad.details["n_quad_points"],
                "adaptive_refinement_levels": cert_ad["refinement_levels"],
                "adaptive_cond_ratio": r_ad.details["cond_ratio"],
                "adaptive_rel_err": err_ad,
                "cert_quad_bound": cert_ad["quad_err_bound"],
                "cert_round_bound": cert_ad["round_err_bound"],
                "cert_total_bound": cert_ad["total_err_bound"],
                "certified": cert_ad["certified"],
            }
        )

    # 4c. Dense Non-Low-Rank Symmetric Matrix Degradation Curves (n=8, alpha_i=2, 50-digit mpmath DP)
    #     At n=8, K has 28 off-diagonal entries so rank r <= 4 genuinely cannot compress full-rank GOE.
    rng_d = np.random.default_rng(888)
    n_dn, a_dn = 8, 2
    alpha_dn = np.full(n_dn, a_dn, dtype=int)
    b_dn = rng_d.uniform(0.7, 1.5, n_dn)
    Q_orth, _ = np.linalg.qr(rng_d.standard_normal((n_dn, n_dn)))
    d_base = rng_d.uniform(0.8, 1.4, n_dn)

    # Family 1: Slowly decaying dense mixed-sign spectrum (sigma_k = 0.45 * 0.40^(k-1))
    eigs_decay = np.array([0.45, -0.18, 0.072, -0.029, 0.012, -0.005, 0.002, -0.001])
    K_decay = np.diag(d_base) + (Q_orth * eigs_decay) @ Q_orth.T

    # Family 2: Flat-spectrum dense indefinite Gaussian GOE (uncompressible full-rank)
    G = rng_d.standard_normal((n_dn, n_dn))
    K_goe = np.diag(d_base) + 0.22 * (G + G.T) / np.sqrt(2.0 * n_dn)

    for fam_name, K_mat in [
        ("decaying_dense_mixed_sign", K_decay),
        ("flat_goe_dense_indefinite", K_goe),
    ]:
        ref_mp = mpmath_hermite_exact_dp(alpha_dn, b_dn, K_mat, dps=50)
        curve_rows: List[Dict[str, Any]] = []
        for r_cap in [1, 2, 3, 4]:
            res_r = adaptive_rank_hs_solver(
                alpha_dn, b_dn, K_mat, max_rank=r_cap, rank_tol=1e-12, backend="cpp"
            )
            true_err = _mp_rel_err(res_r.sign, res_r.log_abs, ref_mp)
            rd = res_r.details["rank_detection"]
            cert = res_r.details["error_certificate"]
            curve_rows.append(
                {
                    "max_rank_r": r_cap,
                    "detected_rank": rd["detected_rank"],
                    "matrix_rel_fro_err": rd["rel_fro_err"],
                    "true_rel_err_vs_mpmath": true_err,
                    "cert_rank_trunc_bound": cert["rank_trunc_err_bound"],
                    "cert_total_err_bound": cert["total_err_bound"],
                    "certified": cert["certified"],
                    "n_quad_points": res_r.details["n_quad_points"],
                }
            )
        results["dense_degradation_curves"][fam_name] = curve_rows

    return results


# ---------------------------------------------------------------------------
# Suite 5: Honest Same-Language bypass_mean & End-to-End Comparison
# ---------------------------------------------------------------------------

CPP_BYPASS_BENCH_SRC = r"""
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

std::vector<double> solve_dense(const std::vector<double>& d,
                                const std::vector<double>& u,
                                const std::vector<double>& b,
                                double sign) {
    int n = static_cast<int>(d.size());
    std::vector<double> A(n * n, 0.0);
    std::vector<double> rhs = b;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[i * n + j] = sign * u[i] * u[j];
        }
        A[i * n + i] += d[i];
    }
    for (int k = 0; k < n; ++k) {
        double piv = A[k * n + k];
        for (int i = k + 1; i < n; ++i) {
            double fac = A[i * n + k] / piv;
            rhs[i] -= fac * rhs[k];
            double* row_i = &A[i * n];
            const double* row_k = &A[k * n];
            for (int j = k + 1; j < n; ++j) {
                row_i[j] -= fac * row_k[j];
            }
        }
    }
    std::vector<double> x(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double s = rhs[i];
        const double* row_i = &A[i * n];
        for (int j = i + 1; j < n; ++j) {
            s -= row_i[j] * x[j];
        }
        x[i] = s / row_i[i];
    }
    return x;
}

std::vector<double> solve_structured(const std::vector<double>& d,
                                     const std::vector<double>& u,
                                     const std::vector<double>& b,
                                     double sign) {
    int n = static_cast<int>(d.size());
    std::vector<double> x(n);
    double u_invd_u = 0.0;
    double u_invd_b = 0.0;
    for (int i = 0; i < n; ++i) {
        double inv_d = 1.0 / d[i];
        u_invd_u += u[i] * u[i] * inv_d;
        u_invd_b += u[i] * b[i] * inv_d;
    }
    double coeff = (sign * u_invd_b) / (1.0 + sign * u_invd_u);
    for (int i = 0; i < n; ++i) {
        x[i] = (b[i] - coeff * u[i]) / d[i];
    }
    return x;
}

int main() {
    std::vector<int> ns = {32, 64, 128, 256, 512, 1024};
    std::cout << std::fixed << std::setprecision(6);
    for (int n : ns) {
        std::vector<double> d(n), u(n), b(n);
        for (int i = 0; i < n; ++i) {
            d[i] = 1.5 + 0.01 * (i % 17);
            u[i] = 0.1 + 0.005 * (i % 13);
            b[i] = 0.7 + 0.02 * (i % 11);
        }
        int reps_dense = (n <= 128) ? 200 : ((n <= 256) ? 30 : ((n <= 512) ? 5 : 2));
        int reps_struct = 20000;

        volatile double sink = 0.0;
        auto xd = solve_dense(d, u, b, 1.0);
        auto xs = solve_structured(d, u, b, 1.0);
        double max_err = 0.0;
        for (int i = 0; i < n; ++i) max_err = std::max(max_err, std::abs(xd[i] - xs[i]));

        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps_dense; ++r) {
            auto x = solve_dense(d, u, b, 1.0);
            sink += x[0];
        }
        auto t1 = std::chrono::steady_clock::now();
        double dense_us = std::chrono::duration<double, std::micro>(t1 - t0).count() / reps_dense;

        auto t2 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps_struct; ++r) {
            auto x = solve_structured(d, u, b, 1.0);
            sink += x[0];
        }
        auto t3 = std::chrono::steady_clock::now();
        double struct_us = std::chrono::duration<double, std::micro>(t3 - t2).count() / reps_struct;

        std::cout << n << "," << dense_us << "," << struct_us << ","
                  << (dense_us / struct_us) << "," << std::scientific << max_err
                  << std::fixed << "\n";
    }
    return 0;
}
"""


def run_suite5_honest_baselines() -> Dict[str, Any]:
    rng = np.random.default_rng(999)
    results: Dict[str, Any] = {
        "cpp_O3_bypass_mean": [],
        "numpy_bypass_mean": [],
        "end_to_end_solver_comparison": [],
    }

    with tempfile.TemporaryDirectory() as tmpdir:
        cpp_path = os.path.join(tmpdir, "bypass_bench.cpp")
        bin_path = os.path.join(tmpdir, "bypass_bench")
        with open(cpp_path, "w", encoding="utf-8") as f:
            f.write(CPP_BYPASS_BENCH_SRC)
        subprocess.run(
            ["g++", "-O3", "-march=native", cpp_path, "-o", bin_path],
            check=True,
        )
        proc = subprocess.run([bin_path], check=True, capture_output=True, text=True)
        for line in proc.stdout.strip().splitlines():
            parts = line.split(",")
            results["cpp_O3_bypass_mean"].append(
                {
                    "n": int(parts[0]),
                    "dense_O_n3_us": float(parts[1]),
                    "structured_O_n_us": float(parts[2]),
                    "same_language_speedup": float(parts[3]),
                    "max_abs_err": float(parts[4]),
                }
            )

    for n in [32, 64, 128, 256, 512, 1024]:
        d = rng.uniform(1.0, 2.0, n)
        u = rng.uniform(0.1, 0.5, n)
        b = rng.uniform(0.5, 1.5, n)
        xd = bypass_mean_dense_numpy(d, u, b)
        xs = bypass_mean_structured_numpy(d, u, b)
        max_err = float(np.max(np.abs(xd - xs)))
        assert max_err < 1e-13

        reps_d = 50 if n <= 256 else 10
        reps_s = 500
        t0 = time.perf_counter()
        for _ in range(reps_d):
            bypass_mean_dense_numpy(d, u, b)
        t_dense_us = (time.perf_counter() - t0) * 1e6 / reps_d

        t0 = time.perf_counter()
        for _ in range(reps_s):
            bypass_mean_structured_numpy(d, u, b)
        t_struct_us = (time.perf_counter() - t0) * 1e6 / reps_s

        results["numpy_bypass_mean"].append(
            {
                "n": n,
                "dense_O_n3_us": t_dense_us,
                "structured_O_n_us": t_struct_us,
                "same_language_speedup": t_dense_us / t_struct_us,
                "max_abs_err": max_err,
            }
        )

    # End-to-end complete derivative solver comparison (DP vs NumPy vs C++ -O3)
    e2e_cases = [
        (5, 4, "n5_a4_3125_states"),
        (6, 4, "n6_a4_15625_states"),
        (7, 4, "n7_a4_78125_states"),
        (8, 3, "n8_a3_65536_states"),
    ]
    for n, a_val, label in e2e_cases:
        alpha = np.full(n, a_val, dtype=int)
        b = rng.uniform(0.5, 1.5, n)
        d = rng.uniform(0.8, 1.5, n)
        u = rng.uniform(0.2, 0.6, n)
        v = rng.uniform(0.2, 0.6, n)
        K_pos = np.diag(d) + np.triu(np.outer(u, v), 1) + np.tril(np.outer(v, u), -1)

        W = rng.uniform(0.15, 0.35, (2, n))
        signs = [1.0, -1.0]

        reps_dp = 3 if (a_val + 1) ** n <= 20_000 else 1
        t_dp_ms = median_time_ms(
            lambda: hermite_exact_deriv_general(alpha, b, K_pos),
            repeats=reps_dp,
            warmup=0,
        )
        t_res_np = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="numpy"),
            repeats=7,
            warmup=2,
        )
        t_res_cpp = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True, backend="cpp"),
            repeats=7,
            warmup=2,
        )
        t_hs_np = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="numpy"),
            repeats=7,
            warmup=2,
        )
        t_hs_cpp = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha, b, d, W, signs, backend="cpp"),
            repeats=7,
            warmup=2,
        )
        results["end_to_end_solver_comparison"].append(
            {
                "case": label,
                "n": n,
                "alpha_i": a_val,
                "dp_states": (a_val + 1) ** n,
                "brute_force_dp_ms": t_dp_ms,
                "v3_residue_numpy_ms": t_res_np,
                "v3_residue_cpp_ms": t_res_cpp,
                "v3_hs_R2_numpy_ms": t_hs_np,
                "v3_hs_R2_cpp_ms": t_hs_cpp,
                "speedup_residue_cpp_vs_dp": t_dp_ms / t_res_cpp,
                "speedup_hs_cpp_vs_dp": t_dp_ms / t_hs_cpp,
            }
        )

    return results


def main() -> None:
    t_start = time.perf_counter()
    assert get_cpp_library() is not None, "Failed to load C++ -O3 kernel library!"
    print("[1/5] Running Suite 1: Exactness, Circuit Breaker & Hard Regression Assertions...")
    s1 = run_suite1_exactness_and_regressions()
    print("[2/5] Running Suite 2: Core Positive Residue (NumPy vs C++ -O3 vs Dense)...")
    s2 = run_suite2_positive_residue()
    print("[3/5] Running Suite 3: Auto-Rank Detection, Adaptive HS, Error Cert & C++ -O3...")
    s3 = run_suite3_adaptive_hs_and_cpp()
    print("[4/5] Running Suite 4: Failure Boundaries (r=1..4, Oscillation, Dense Degradation)...")
    s4 = run_suite4_failure_boundaries()
    print("[5/5] Running Suite 5: Honest Same-Language bypass_mean & End-to-End Baselines...")
    s5 = run_suite5_honest_baselines()

    gxx_ver = subprocess.check_output(["g++", "--version"], text=True).splitlines()[0]
    payload = {
        "metadata": {
            "version": "v3",
            "date": "2026-12-15",
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mp.__version__,
            "g++": gxx_ver,
            "platform": platform.platform(),
            "env_threads": {
                "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
                "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
                "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS"),
            },
            "total_benchmark_wall_s": time.perf_counter() - t_start,
        },
        "suite1_exactness_and_regressions": s1,
        "suite2_positive_residue_numpy_vs_cpp": s2,
        "suite3_adaptive_hs_and_cpp": s3,
        "suite4_failure_boundaries": s4,
        "suite5_honest_same_language_and_e2e": s5,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"All v3 assertions passed! Wrote {out_path} in {payload['metadata']['total_benchmark_wall_s']:.2f}s.")


if __name__ == "__main__":
    main()
