"""
Reproducible Benchmark & Verification Suite for Structured Derivative Solvers (v2)
==================================================================================
Runs all correctness, numerical stability, multi-precision (mpmath) verification,
C++ (g++ -O3) / NumPy same-language bypass_mean microbenchmarks, and end-to-end
solver benchmarks, saving full structured outputs to `results.json`.
"""

from __future__ import annotations

import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time
from typing import Any, Dict, List

import mpmath as mp
import numpy as np
from scipy.special import gammaln

from improved_algo import (
    MAX_EXACT_DP_STATES,
    bypass_mean_dense_numpy,
    bypass_mean_dense_pure_python,
    bypass_mean_structured_numpy,
    hermite_exact_deriv_general,
    residue_dense_untruncated_baseline,
    residue_positive_rank1_solver,
    signed_lowrank_hs_solver,
)


# ---------------------------------------------------------------------------
# High-precision mpmath exact references (50-digit arithmetic)
# ---------------------------------------------------------------------------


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

    # Precompute factorials up to S
    S = sum(alpha_i)
    fact = [mp.mpf(1)] * (S + 1)
    for k in range(1, S + 1):
        fact[k] = fact[k - 1] * k
    inv_fact = [mp.mpf(1) / f for f in fact]

    p = [mp.mpf(1)]  # p[k] for k = 0..len(p)-1
    pref = 0

    for i in range(n):
        ai = alpha_i[i]
        pref += ai
        cap_k = min(pref, suffix[i])
        # 1D Hermite tilde coefficients
        h = [mp.mpf(0)] * (ai + 1)
        h[0] = mp.mpf(1)
        if ai >= 1:
            h[1] = b_m[i]
        for t in range(2, ai + 1):
            h[t] = (b_m[i] * h[t - 1] + d_m[i] * h[t - 2]) / t

        # v_pow[m] = v_i^m / m!, u_pow[r] = u_i^r / r!
        v_pow = [mp.mpf(1)] * (ai + 1)
        u_pow = [mp.mpf(1)] * (ai + 1)
        for m in range(1, ai + 1):
            v_pow[m] = v_pow[m - 1] * v_m[i] / m
            u_pow[m] = u_pow[m - 1] * u_m[i] / m

        # Stage 1: for q = 0..min(cap_k, len(p)-1)
        q_max = min(cap_k, len(p) - 1)
        # F[q][m] = binom(q+m, m) * v_i^m * p[q+m] = (q+m)!/q! * (v_i^m/m!) * p[q+m]
        B = [[mp.mpf(0)] * (ai + 1) for _ in range(q_max + 1)]
        for q in range(q_max + 1):
            inv_qf = inv_fact[q]
            m_lim = min(ai, len(p) - 1 - q)
            F_q = [
                fact[q + m] * inv_qf * v_pow[m] * p[q + m]
                for m in range(m_lim + 1)
            ]
            # B[q][s] = sum_{m=0}^{min(s, m_lim)} F_q[m] * h[s - m]
            B_q = B[q]
            for s in range(ai + 1):
                acc = mp.mpf(0)
                lim = s if s <= m_lim else m_lim
                for m in range(lim + 1):
                    acc += F_q[m] * h[s - m]
                B_q[s] = acc

        # Stage 2: k = 0..cap_k (or just 0 at last step)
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
    """
    Exact polynomial-moment contraction in 50-digit mpmath for R in {1, 2}.
    """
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


def median_time_ms(fn, repeats: int = 5, warmup: int = 1) -> float:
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
# Suite 1: Exactness vs Brute-Force DP + Circuit Breaker Verification
# ---------------------------------------------------------------------------


def run_suite1_exactness() -> Dict[str, Any]:
    rng = np.random.default_rng(2026)
    results: Dict[str, Any] = {"small_exact_checks": [], "circuit_breaker": {}}

    # 1a. Positive rank-1 semiseparable vs exact Hermite DP
    for n, alpha in [(5, [3, 4, 3, 2, 3]), (6, [3, 3, 3, 3, 3, 3])]:
        b = rng.uniform(0.5, 1.8, n)
        d = rng.uniform(0.3, 1.2, n)
        u = rng.uniform(0.2, 0.9, n)
        v = rng.uniform(0.2, 0.9, n)
        K = np.diag(d)
        for i in range(n):
            for j in range(i + 1, n):
                K[i, j] = u[i] * v[j]
                K[j, i] = u[i] * v[j]
        exact = hermite_exact_deriv_general(alpha, b, K)
        res = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True)
        rel_err = abs(res.value - exact) / abs(exact)
        assert rel_err < 1e-13, f"Positive rank-1 rel_err={rel_err}"
        results["small_exact_checks"].append(
            {
                "case": f"positive_rank1_n{n}_S{sum(alpha)}",
                "n": n,
                "alpha": alpha,
                "exact_dp": exact,
                "solver_val": res.value,
                "rel_err": rel_err,
                "method": res.method,
            }
        )

    # 1b. Signed low-rank (with negative factor) vs exact Hermite DP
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
        res = signed_lowrank_hs_solver(alpha, b, d, W, signs)
        rel_err = abs(res.value - exact) / abs(exact)
        assert rel_err < 1e-13, f"Signed low-rank rel_err={rel_err}"
        results["small_exact_checks"].append(
            {
                "case": f"signed_lowrank_n{n}_S{sum(alpha)}_R{R}",
                "n": n,
                "alpha": alpha,
                "signs": signs,
                "exact_dp": exact,
                "solver_val": res.value,
                "rel_err": rel_err,
                "method": res.method,
                "n_quad_points": res.details["n_quad_points"],
            }
        )

    # 1c. Verify circuit breaker refuses n=8, alpha_i=5 (1,679,616 states)
    t0 = time.perf_counter()
    raised = False
    msg = ""
    try:
        hermite_exact_deriv_general([5] * 8, np.ones(8), np.eye(8))
    except ValueError as exc:
        raised = True
        msg = str(exc)
    dt_ms = (time.perf_counter() - t0) * 1e3
    assert raised, "Circuit breaker failed to reject 1.68M state problem!"
    results["circuit_breaker"] = {
        "max_states": MAX_EXACT_DP_STATES,
        "test_shape": [5] * 8,
        "test_states": 6**8,
        "raised_value_error": raised,
        "error_message": msg,
        "rejection_time_ms": dt_ms,
    }
    return results


# ---------------------------------------------------------------------------
# Suite 2: Log-Space + Adaptive Window Residue Solver (Large S & Large lambda)
# ---------------------------------------------------------------------------


def run_suite2_positive_residue() -> Dict[str, Any]:
    rng = np.random.default_rng(77)
    results: Dict[str, Any] = {
        "high_order_mpmath_checks": [],
        "large_mean_poisson_stress": [],
        "scaling_vs_dense_baseline": [],
    }

    # 2a. n=10, alpha_i=25 (S=250) and n=10, alpha_i=30 (S=300) vs 50-digit mpmath
    # plus n=20, alpha_i=25 (S=500) to showcase window compression
    for n, a_val, do_mpmath in [(10, 25, True), (10, 30, True), (20, 25, False)]:
        alpha = np.full(n, a_val, dtype=int)
        b = rng.uniform(0.5, 2.0, n)
        d = rng.uniform(0.2, 1.0, n)
        u = rng.uniform(0.2, 0.8, n)
        v = rng.uniform(0.2, 0.8, n)

        res_full = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=False)
        res_win = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True)
        t_full_ms = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=False),
            repeats=5,
        )
        t_win_ms = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True),
            repeats=5,
        )

        entry: Dict[str, Any] = {
            "n": n,
            "alpha_i": a_val,
            "total_order_S": int(n * a_val),
            "log_abs_banded_full": res_full.log_abs,
            "log_abs_adaptive_window": res_win.log_abs,
            "abs_log_diff_win_vs_full": abs(res_win.log_abs - res_full.log_abs),
            "max_window_width": res_win.details["max_window_width"],
            "full_cap_width": res_win.details["full_cap_width"],
            "window_compression_ratio": (
                res_win.details["full_cap_width"] / res_win.details["max_window_width"]
            ),
            "time_banded_full_ms": t_full_ms,
            "time_adaptive_window_ms": t_win_ms,
        }
        if do_mpmath:
            ref_log = mpmath_residue_positive_rank1_ref(alpha, b, d, u, v, dps=50)
            # Relative error on D(alpha): |exp(log_hat - ref_log) - 1|
            rel_err = float(abs(mp.expm1(mp.mpf(res_win.log_abs) - ref_log)))
            assert rel_err < 1e-12, f"mpmath check failed: rel_err={rel_err}"
            entry["mpmath_50dps_log_abs"] = float(ref_log)
            entry["rel_err_vs_mpmath"] = rel_err
        results["high_order_mpmath_checks"].append(entry)

    # 2b. Large-mean Poisson stress test (lambda >= 750, where exp(-lambda) == 0.0 in float64)
    for lam in [750.0, 1000.0, 2000.0]:
        n = 10
        alpha = np.full(n, 20, dtype=int)
        # Poisson-like regime: large linear rate b_i ~ lam, small quadratic/coupling
        b = np.full(n, lam, dtype=np.float64) + rng.uniform(0.0, 5.0, n)
        d = rng.uniform(0.5, 2.0, n)
        u = rng.uniform(0.1, 0.5, n)
        v = rng.uniform(0.1, 0.5, n)
        t_ms = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True),
            repeats=5,
        )
        res = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True)
        ref_log = mpmath_residue_positive_rank1_ref(alpha, b, d, u, v, dps=50)
        rel_err = float(abs(mp.expm1(mp.mpf(res.log_abs) - ref_log)))
        assert np.isfinite(res.log_abs) and rel_err < 1e-12
        results["large_mean_poisson_stress"].append(
            {
                "lambda": lam,
                "float64_exp_minus_lambda": float(np.exp(-lam)),
                "n": n,
                "alpha_i": 20,
                "log_abs": res.log_abs,
                "mpmath_50dps_log_abs": float(ref_log),
                "rel_err_vs_mpmath": rel_err,
                "max_window_width": res.details["max_window_width"],
                "full_cap_width": res.details["full_cap_width"],
                "time_ms": t_ms,
            }
        )

    # 2c. Same-language (NumPy) scaling: dense O(n S^3) vs banded+adaptive window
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
        t_win = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True),
            repeats=5,
            warmup=1,
        )
        res_d = residue_dense_untruncated_baseline(alpha, b, d, u, v)
        res_w = residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True)
        rel_diff = float(abs(np.expm1(res_w.log_abs - res_d.log_abs)))
        assert rel_diff < 1e-12
        results["scaling_vs_dense_baseline"].append(
            {
                "n": n,
                "alpha_i": a_val,
                "total_order_S": int(n * a_val),
                "dense_O_nS3_ms": t_dense,
                "adaptive_window_ms": t_win,
                "same_language_speedup": t_dense / t_win,
                "max_window_width": res_w.details["max_window_width"],
                "full_cap_width": res_w.details["full_cap_width"],
                "rel_diff": rel_diff,
            }
        )

    return results


# ---------------------------------------------------------------------------
# Suite 3: Signed Low-Rank Hubbard-Stratonovich / Gauss-Hermite Solver
# ---------------------------------------------------------------------------


def run_suite3_signed_lowrank() -> Dict[str, Any]:
    rng = np.random.default_rng(123)
    cases = [
        (8, 5, 1, [-1.0], "jump_neg_rank1_n8_a5"),
        (8, 5, 2, [1.0, -1.0], "mixed_rank2_n8_a5"),
        (10, 10, 1, [-1.0], "jump_neg_rank1_n10_a10"),
        (10, 10, 2, [1.0, -1.0], "mixed_rank2_n10_a10"),
        (10, 15, 1, [-1.0], "jump_neg_rank1_n10_a15"),
    ]
    rows: List[Dict[str, Any]] = []
    for n, a_val, R, signs, label in cases:
        alpha = np.full(n, a_val, dtype=int)
        b = rng.uniform(0.5, 1.5, n)
        d = rng.uniform(0.8, 1.5, n)
        W = rng.uniform(0.15, 0.35, (R, n))

        res = signed_lowrank_hs_solver(alpha, b, d, W, signs)
        t_ms = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha, b, d, W, signs),
            repeats=7,
            warmup=2,
        )
        ref = mpmath_signed_lowrank_ref(alpha, b, d, W, signs, dps=50)
        ref_sgn = 1 if ref > 0 else (-1 if ref < 0 else 0)
        est_mp = mp.mpf(res.sign) * mp.exp(mp.mpf(res.log_abs))
        rel_err = float(abs(est_mp - ref) / abs(ref))
        assert res.sign == ref_sgn and rel_err < 1e-12, (
            f"Signed case {label} failed: rel_err={rel_err}"
        )
        brute_states = (a_val + 1) ** n
        rows.append(
            {
                "case": label,
                "n": n,
                "alpha_i": a_val,
                "total_order_S": int(n * a_val),
                "rank_R": R,
                "signs": signs,
                "brute_force_dp_states": brute_states,
                "brute_force_mem_gb": brute_states * 8 / (1024**3),
                "method": res.method,
                "n_quad_points": res.details["n_quad_points"],
                "cond_ratio": res.details["cond_ratio"],
                "time_ms": t_ms,
                "sign": res.sign,
                "log_abs": res.log_abs,
                "rel_err_vs_mpmath": rel_err,
            }
        )
    return {"signed_lowrank_cases": rows}


# ---------------------------------------------------------------------------
# Suite 4: Honest Same-Language Baselines (C++ g++ -O3, NumPy) & End-to-End
# ---------------------------------------------------------------------------

CPP_BYPASS_BENCH_SRC = r"""
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

// O(n^3) dense Gaussian elimination (no external BLAS, pure C++ -O3)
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

// O(n) Sherman-Morrison structured solver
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
        // Verify numerical agreement first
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


def run_suite4_honest_baselines() -> Dict[str, Any]:
    rng = np.random.default_rng(999)
    results: Dict[str, Any] = {
        "cpp_O3_bypass_mean": [],
        "numpy_bypass_mean": [],
        "language_gap_audit": [],
        "end_to_end_solver_comparison": [],
    }

    # 4a. Compile and run C++ (g++ -O3) same-language bypass_mean benchmark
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

    # 4b. Uniform NumPy same-language bypass_mean benchmark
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

    # 4b-audit. Quantify Python triple-loop vs NumPy language artifact
    for n in [64, 128]:
        d = rng.uniform(1.0, 2.0, n)
        u = rng.uniform(0.1, 0.5, n)
        b = rng.uniform(0.5, 1.5, n)
        d_l, u_l, b_l = d.tolist(), u.tolist(), b.tolist()
        reps_py = 3 if n == 64 else 1
        t0 = time.perf_counter()
        for _ in range(reps_py):
            bypass_mean_dense_pure_python(d_l, u_l, b_l)
        t_py_dense_us = (time.perf_counter() - t0) * 1e6 / reps_py

        np_row = next(r for r in results["numpy_bypass_mean"] if r["n"] == n)
        results["language_gap_audit"].append(
            {
                "n": n,
                "pure_python_dense_us": t_py_dense_us,
                "numpy_dense_us": np_row["dense_O_n3_us"],
                "numpy_structured_us": np_row["structured_O_n_us"],
                "language_gap_factor": t_py_dense_us / np_row["dense_O_n3_us"],
                "true_same_lang_numpy_speedup": np_row["same_language_speedup"],
                "inflated_cross_lang_ratio": t_py_dense_us / np_row["structured_O_n_us"],
            }
        )

    # 4c. End-to-end complete derivative solver comparison (feasible brute-force DP sizes)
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
        K_pos = np.diag(d)
        for i in range(n):
            for j in range(i + 1, n):
                K_pos[i, j] = u[i] * v[j]
                K_pos[j, i] = u[i] * v[j]

        W = rng.uniform(0.15, 0.35, (2, n))
        signs = [1.0, -1.0]
        K_signed = np.diag(d) + W[0][:, None] * W[0][None, :] - W[1][:, None] * W[1][None, :]

        reps_dp = 3 if (a_val + 1) ** n <= 20_000 else 1
        t_dp_ms = median_time_ms(
            lambda: hermite_exact_deriv_general(alpha, b, K_pos),
            repeats=reps_dp,
            warmup=0,
        )
        t_res_ms = median_time_ms(
            lambda: residue_positive_rank1_solver(alpha, b, d, u, v, use_window=True),
            repeats=7,
            warmup=2,
        )
        t_hs_ms = median_time_ms(
            lambda: signed_lowrank_hs_solver(alpha, b, d, W, signs),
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
                "v2_residue_pos_rank1_ms": t_res_ms,
                "v2_signed_lowrank_hs_ms": t_hs_ms,
                "e2e_speedup_residue_vs_dp": t_dp_ms / t_res_ms,
                "e2e_speedup_hs_vs_dp": t_dp_ms / t_hs_ms,
            }
        )

    return results


def main() -> None:
    t_start = time.perf_counter()
    print("[1/4] Running Suite 1: Exactness & Circuit Breaker...")
    s1 = run_suite1_exactness()
    print("[2/4] Running Suite 2: Log-Space + Adaptive Window Residue Solver...")
    s2 = run_suite2_positive_residue()
    print("[3/4] Running Suite 3: Signed Low-Rank Hubbard-Stratonovich Solver...")
    s3 = run_suite3_signed_lowrank()
    print("[4/4] Running Suite 4: Honest Same-Language & End-to-End Baselines...")
    s4 = run_suite4_honest_baselines()

    gxx_ver = subprocess.check_output(["g++", "--version"], text=True).splitlines()[0]
    payload = {
        "metadata": {
            "date": "2026-12-14",
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "mpmath": mp.__version__,
            "g++": gxx_ver,
            "platform": platform.platform(),
            "total_benchmark_wall_s": time.perf_counter() - t_start,
        },
        "suite1_exactness_and_circuit_breaker": s1,
        "suite2_positive_residue_log_adaptive": s2,
        "suite3_signed_lowrank_hs": s3,
        "suite4_honest_same_language_and_e2e": s4,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"All assertions passed! Wrote {out_path} in {payload['metadata']['total_benchmark_wall_s']:.2f}s.")


if __name__ == "__main__":
    main()
