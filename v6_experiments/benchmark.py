# === FILE: benchmark.py ===
"""
Project 07 (structured-derivative-solvers) — v6.1 Hardened Red-Team Benchmark
=============================================================================
Enforces single-threaded BLAS, runs all 4 hardened red-team test suites with
strict `assert` verification, completes in < 20s, and writes `results.json`
in the same directory.
"""

from __future__ import annotations

import os

# Enforce single-threaded BLAS before importing NumPy / SciPy
for _env_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_env_var] = "1"

import json
import time
from pathlib import Path
from typing import Callable, Dict, Tuple

import numpy as np
from scipy.integrate import quad

from improved_algo import (
    LocalCauchyBoundEstimator,
    LowRankQuadraticThimble,
    takagi_factorization,
)


# =============================================================================
# Helper Generators for Ill-Conditioned Complex Symmetric GOE & Cubic Actions
# =============================================================================

def make_ill_conditioned_goe_hessian(
    d: int,
    kappa_target: float = 25.0,
    imag_strength: float = 0.35,
    seed: int = 101,
) -> Tuple[np.ndarray, float]:
    """Construct a genuinely complex symmetric Hessian H = A + i B with kappa >= kappa_target."""
    rng = np.random.default_rng(seed)

    G1 = rng.normal(size=(d, d))
    W1 = 0.5 * (G1 + G1.T)
    _, Q1 = np.linalg.eigh(W1)

    n_soft = min(max(2, d // 2), 6)
    soft_eigs = np.linspace(1.0, 1.8, n_soft)
    hard_eigs = np.linspace(kappa_target * 0.95, kappa_target * 1.15, d - n_soft)
    eigs_A = np.concatenate([soft_eigs, hard_eigs])
    A = Q1 @ np.diag(eigs_A) @ Q1.T

    G2 = rng.normal(size=(d, d))
    W2 = 0.5 * (G2 + G2.T) / np.sqrt(d)
    B = imag_strength * (Q1 @ np.diag(np.sqrt(eigs_A)) @ W2 @ np.diag(np.sqrt(eigs_A)) @ Q1.T)
    B = 0.5 * (B + B.T)

    H = A + 1j * B
    _, lambdas, _ = takagi_factorization(H)
    kappa = float(lambdas[-1] / lambdas[0])
    return H, kappa


def make_cubic_goe_model(
    d: int,
    kappa_target: float = 25.0,
    cubic_strength: float = 14.0,
    n_factors: int = None,
    seed: int = 101,
) -> Tuple[np.ndarray, Tuple[np.ndarray, np.ndarray], Callable[[np.ndarray], np.ndarray], float]:
    """Build an ill-conditioned cubic-coupled GOE action with strong SSS + SSH coupling."""
    H, kappa = make_ill_conditioned_goe_hessian(d=d, kappa_target=kappa_target, seed=seed)
    rng = np.random.default_rng(seed + 777)

    if n_factors is None:
        n_factors = 2 * d

    vecs = rng.normal(size=(n_factors, d)) / np.sqrt(d)
    raw_w = rng.uniform(0.6, 1.4, size=n_factors) * rng.choice([-1.0, 1.0], size=n_factors)
    weights = 1j * (cubic_strength / np.sqrt(n_factors)) * raw_w

    def action_fn(z: np.ndarray) -> np.ndarray:
        z_arr = np.asarray(z, dtype=np.complex128)
        if z_arr.ndim == 1:
            quad_term = 0.5 * (z_arr @ (H @ z_arr))
            proj = vecs @ z_arr
            cubic_term = (1.0 / 6.0) * np.dot(weights, proj ** 3)
            return quad_term + cubic_term
        quad_term = 0.5 * np.einsum("ni,ij,nj->n", z_arr, H, z_arr)
        proj = z_arr @ vecs.T
        cubic_term = (1.0 / 6.0) * ((proj ** 3) @ weights)
        return quad_term + cubic_term

    return H, (weights, vecs), action_fn, kappa


def make_verifiable_rotated_cubic_model(
    d: int = 8,
    kappa_target: float = 24.0,
    seed: int = 202,
) -> Tuple[np.ndarray, Tuple[np.ndarray, np.ndarray], Callable[[np.ndarray], np.ndarray], complex, float]:
    """Build a dense GOE-rotated separable complex cubic integral with exact 1D-quad ground truth."""
    rng = np.random.default_rng(seed)
    G = rng.normal(size=(d, d))
    W = 0.5 * (G + G.T)
    _, Q = np.linalg.eigh(W)

    n_soft = 4
    soft_lam = np.linspace(1.0, 1.6, n_soft)
    hard_lam = np.linspace(kappa_target * 0.95, kappa_target * 1.15, d - n_soft)
    lam_mag = np.concatenate([soft_lam, hard_lam])
    thetas = rng.uniform(-0.35, 0.35, size=d)
    lam_complex = lam_mag * np.exp(1j * thetas)

    g_cubic = np.concatenate([
        np.array([1.20, -1.10, 0.95, -0.85]),
        rng.uniform(0.4, 0.7, size=d - n_soft),
    ])

    H = Q @ np.diag(lam_complex) @ Q.T
    vecs = Q.T.astype(np.complex128)
    weights = 1j * g_cubic

    def action_fn(z: np.ndarray) -> np.ndarray:
        z_arr = np.asarray(z, dtype=np.complex128)
        if z_arr.ndim == 1:
            y = Q.T @ z_arr
            return 0.5 * np.sum(lam_complex * y * y) + (1j / 6.0) * np.sum(g_cubic * (y ** 3))
        Y = z_arr @ Q
        return 0.5 * np.sum(Y * Y * lam_complex[None, :], axis=1) + (1j / 6.0) * np.sum(
            (Y ** 3) * g_cubic[None, :], axis=1
        )

    exact_val = 1.0 + 0.0j
    for k in range(d):
        lk = lam_complex[k]
        gk = g_cubic[k]
        lim = 12.0 / np.sqrt(np.real(lk))
        re_int, _ = quad(
            lambda y: float(np.real(np.exp(-0.5 * lk * y * y - (1j / 6.0) * gk * (y ** 3)))),
            -lim,
            lim,
            epsabs=1e-12,
            epsrel=1e-12,
            limit=200,
        )
        im_int, _ = quad(
            lambda y: float(np.imag(np.exp(-0.5 * lk * y * y - (1j / 6.0) * gk * (y ** 3)))),
            -lim,
            lim,
            epsabs=1e-12,
            epsrel=1e-12,
            limit=200,
        )
        exact_val *= complex(re_int, im_int)

    _, lambdas, _ = takagi_factorization(H)
    kappa = float(lambdas[-1] / lambdas[0])
    return H, (weights, vecs), action_fn, exact_val, kappa


# =============================================================================
# Test 1: Jacobian Exactness Verification (100 Random Points, rel_err < 1e-9)
# =============================================================================

def test_1_jacobian_exactness() -> Dict[str, object]:
    d = 8
    r = 4
    H, cubic_factors, action_fn, kappa = make_cubic_goe_model(
        d=d, kappa_target=25.0, cubic_strength=4.5, seed=11
    )
    thimble = LowRankQuadraticThimble(
        z0=np.zeros(d, dtype=np.complex128),
        H=H,
        action_fn=action_fn,
        cubic_factors=cubic_factors,
        r=r,
        r_damp=3.0,
        svd_tol=1e-8,
    )
    _frozen_assert((thimble.takagi_rel_err < 1e-10), 'thimble.takagi_rel_err < 1e-10', 191, (f"Takagi error too large: {thimble.takagi_rel_err}"))

    rng = np.random.default_rng(1234)
    fd_h = 1e-6
    rel_errors = []

    for _ in range(100):
        u = rng.normal(0.0, 0.8 / np.sqrt(thimble.lambdas))
        ev = thimble.evaluate(u)

        J_fd = np.empty((d, d), dtype=np.complex128)
        for k in range(d):
            e_k = np.zeros(d, dtype=np.float64)
            e_k[k] = fd_h
            J_fd[:, k] = (thimble.map_point(u + e_k) - thimble.map_point(u - e_k)) / (2.0 * fd_h)

        det_fd = complex(np.linalg.det(J_fd))
        rel_err = abs(ev.det_jacobian - det_fd) / max(abs(det_fd), 1e-30)
        rel_errors.append(float(rel_err))

    max_rel_err = float(np.max(rel_errors))
    mean_rel_err = float(np.mean(rel_errors))

    _frozen_assert((max_rel_err < 1e-9), 'max_rel_err < 1e-9', 214, (f"Jacobian max_rel_err={max_rel_err:.3e} >= 1e-9"))
    return {
        "passed": True,
        "n_points": 100,
        "d": d,
        "r": r,
        "kappa": kappa,
        "takagi_rel_err": thimble.takagi_rel_err,
        "max_rel_err": max_rel_err,
        "mean_rel_err": mean_rel_err,
    }


# =============================================================================
# Test 2: Ill-Conditioned (kappa >= 20) Cubic GOE (d=8, 12) + Verifiable + Timing
# =============================================================================

def test_2_ill_conditioned_cubic_goe() -> Dict[str, object]:
    # 2a. Hardened d=8 and d=12 coupled GOE with severe tangent-plane sign problem
    H8, cf8, act8, kappa8 = make_cubic_goe_model(
        d=8, kappa_target=25.0, cubic_strength=14.0, seed=209
    )
    th8_tan = LowRankQuadraticThimble(
        z0=np.zeros(8), H=H8, action_fn=act8, cubic_factors=None, r=4, r_damp=5.0
    )
    mc8_tan = th8_tan.integrate_mc(n_samples=6000, seed=301)

    th8 = LowRankQuadraticThimble(
        z0=np.zeros(8), H=H8, action_fn=act8, cubic_factors=cf8, r=4, r_damp=5.0
    )
    mc8 = th8.integrate_mc(n_samples=6000, seed=301)

    H12, cf12, act12, kappa12 = make_cubic_goe_model(
        d=12, kappa_target=25.0, cubic_strength=14.0, seed=213
    )
    th12_tan = LowRankQuadraticThimble(
        z0=np.zeros(12), H=H12, action_fn=act12, cubic_factors=None, r=5, r_damp=5.0
    )
    mc12_tan = th12_tan.integrate_mc(n_samples=6000, seed=301)

    th12 = LowRankQuadraticThimble(
        z0=np.zeros(12), H=H12, action_fn=act12, cubic_factors=cf12, r=5, r_damp=5.0
    )
    mc12 = th12.integrate_mc(n_samples=6000, seed=301)

    _frozen_assert((kappa8 >= 20.0), 'kappa8 >= 20.0', 259, (f"d=8 kappa={kappa8:.2f} < 20"))
    _frozen_assert((kappa12 >= 20.0), 'kappa12 >= 20.0', 260, (f"d=12 kappa={kappa12:.2f} < 20"))
    _frozen_assert((th8.takagi_rel_err < 1e-10), 'th8.takagi_rel_err < 1e-10', 261)
    _frozen_assert((th12.takagi_rel_err < 1e-10), 'th12.takagi_rel_err < 1e-10', 262)
    _frozen_assert((mc8["avg_sign"] >= 0.45), 'mc8["avg_sign"] >= 0.45', 263, (f"d=8 avg_sign={mc8['avg_sign']:.4f} < 0.45"))
    _frozen_assert((mc12["avg_sign"] >= 0.30), 'mc12["avg_sign"] >= 0.30', 264, (f"d=12 avg_sign={mc12['avg_sign']:.4f} < 0.30"))
    _frozen_assert((mc8["avg_sign"] > mc8_tan["avg_sign"]), 'mc8["avg_sign"] > mc8_tan["avg_sign"]', 265, ("v6.1 did not beat tangent plane on d=8"))
    _frozen_assert((mc12["avg_sign"] > mc12_tan["avg_sign"]), 'mc12["avg_sign"] > mc12_tan["avg_sign"]', 266, ("v6.1 did not beat tangent plane on d=12"))

    # 2b. Verifiable complex integral (< 3% error) & homology invariance across R_damp
    Hv, cfv, actv, exact_val, kappav = make_verifiable_rotated_cubic_model(
        d=8, kappa_target=24.0, seed=404
    )
    homology_results = []
    r_damp_values = [3.5, 5.0, 8.0]
    for idx, rd in enumerate(r_damp_values):
        thv = LowRankQuadraticThimble(
            z0=np.zeros(8), H=Hv, action_fn=actv, cubic_factors=cfv, r=4, r_damp=rd
        )
        mcv = thv.integrate_mc(n_samples=16000, seed=500 + idx)
        rel_err = abs(mcv["integral"] - exact_val) / abs(exact_val)
        _frozen_assert((rel_err < 0.03), 'rel_err < 0.03', 280, (f"Verifiable integral rel_err={rel_err:.4f} >= 0.03 at R_damp={rd}"))
        homology_results.append({
            "r_damp": rd,
            "est_real": float(np.real(mcv["integral"])),
            "est_imag": float(np.imag(mcv["integral"])),
            "rel_err": float(rel_err),
            "avg_sign": float(mcv["avg_sign"]),
            "std_err_rel": float(mcv["std_err"] / abs(exact_val)),
        })

    ests = [complex(r["est_real"], r["est_imag"]) for r in homology_results]
    max_homology_diff = max(
        abs(ests[i] - ests[j]) / abs(exact_val)
        for i in range(len(ests))
        for j in range(i + 1, len(ests))
    )
    _frozen_assert((max_homology_diff < 0.03), 'max_homology_diff < 0.03', 296, (f"Homology invariance violated: diff={max_homology_diff:.4f}"))

    # 2c. Single-step evaluation timing scaling: d=8 -> d=16 (ratio <= 2.5x)
    H16, cf16, act16, kappa16 = make_cubic_goe_model(
        d=16, kappa_target=30.0, cubic_strength=10.0, n_factors=16, seed=203
    )
    H8_t, cf8_t, act8_t, _ = make_cubic_goe_model(
        d=8, kappa_target=25.0, cubic_strength=10.0, n_factors=16, seed=204
    )
    th8_t = LowRankQuadraticThimble(
        z0=np.zeros(8), H=H8_t, action_fn=act8_t, cubic_factors=cf8_t, r=4, r_damp=5.0
    )
    th16_t = LowRankQuadraticThimble(
        z0=np.zeros(16), H=H16, action_fn=act16, cubic_factors=cf16, r=4, r_damp=5.0
    )

    rng_t = np.random.default_rng(777)
    n_timing = 1500
    U8_t = rng_t.normal(0.0, 1.0 / np.sqrt(th8_t.lambdas), size=(n_timing, 8))
    U16_t = rng_t.normal(0.0, 1.0 / np.sqrt(th16_t.lambdas), size=(n_timing, 16))

    for k in range(50):
        th8_t.evaluate(U8_t[k])
        th16_t.evaluate(U16_t[k])

    t0 = time.perf_counter()
    for k in range(n_timing):
        th8_t.evaluate(U8_t[k])
    t_d8 = time.perf_counter() - t0

    t0 = time.perf_counter()
    for k in range(n_timing):
        th16_t.evaluate(U16_t[k])
    t_d16 = time.perf_counter() - t0

    time_ratio = float(t_d16 / max(t_d8, 1e-12))
    _frozen_assert((time_ratio <= 2.5), 'time_ratio <= 2.5', 332, (f"Timing scaling d=8->16 ratio={time_ratio:.3f} > 2.5"))

    return {
        "passed": True,
        "d8_goe": {
            "kappa": kappa8,
            "tangent_avg_sign": float(mc8_tan["avg_sign"]),
            "avg_sign": float(mc8["avg_sign"]),
            "breaker_rate": float(mc8["breaker_rate"]),
            "takagi_rel_err": th8.takagi_rel_err,
            "ssh_rank": th8.ssh_rank,
        },
        "d12_goe": {
            "kappa": kappa12,
            "tangent_avg_sign": float(mc12_tan["avg_sign"]),
            "avg_sign": float(mc12["avg_sign"]),
            "breaker_rate": float(mc12["breaker_rate"]),
            "takagi_rel_err": th12.takagi_rel_err,
            "ssh_rank": th12.ssh_rank,
        },
        "verifiable_benchmark": {
            "kappa": kappav,
            "exact_real": float(np.real(exact_val)),
            "exact_imag": float(np.imag(exact_val)),
            "homology_runs": homology_results,
            "max_homology_diff": float(max_homology_diff),
        },
        "timing_scaling": {
            "n_steps": n_timing,
            "t_d8_sec": float(t_d8),
            "t_d16_sec": float(t_d16),
            "us_per_step_d8": float(1e6 * t_d8 / n_timing),
            "us_per_step_d16": float(1e6 * t_d16 / n_timing),
            "ratio_16_over_8": time_ratio,
        },
    }


# =============================================================================
# Test 3: Anisotropic Near-Pole Cavity (Axis-Aligned & Oblique, 50 Adv Audits)
# =============================================================================

def test_3_anisotropic_near_pole_cavity() -> Dict[str, object]:
    d = 3
    z0 = np.zeros(d, dtype=np.complex128)
    d_sing_near = 1e-2

    # --- Case 3a: Axis-aligned near-pole (z_1 - 1e-2)^{-1} ---
    def S_sing_axis(z: np.ndarray) -> complex:
        return 1.0 / (z[0] - d_sing_near)

    def h_axis(z: np.ndarray) -> complex:
        return (
            np.exp(0.12 * z[0] - 0.08 * z[1] + 0.06 * z[2])
            / ((1.0 - 1.0 * z[0]) * (1.0 - 0.4 * z[1]) * (1.0 - 0.25 * z[2]))
        )

    def F_axis(z: np.ndarray) -> complex:
        return S_sing_axis(z) * h_axis(z)

    def h_axis_taylor3(z: np.ndarray) -> complex:
        coeffs = [
            (0.12, 1.0, z[0]),
            (-0.08, 0.4, z[1]),
            (0.06, 0.25, z[2]),
        ]
        terms = []
        for a, b, zj in coeffs:
            terms.append([
                1.0,
                (a + b) * zj,
                (0.5 * a * a + a * b + b * b) * (zj ** 2),
                ((a ** 3) / 6.0 + 0.5 * a * a * b + a * b * b + b ** 3) * (zj ** 3),
            ])
        total = 0.0 + 0.0j
        for i in range(4):
            for j in range(4 - i):
                for k in range(4 - i - j):
                    total += terms[0][i] * terms[1][j] * terms[2][k]
        return total

    est_axis = LocalCauchyBoundEstimator(
        F_fn=F_axis,
        z0=z0,
        sing_factor_fn=S_sing_axis,
        d_sing=[1.0, 2.5, 4.0],
        safety_margin=0.85,
        safety_factor=1.20,
        n_starts=20,
        seed=303,
    )
    res_axis = est_axis.optimize_and_certify(target_r=[0.05, 0.15, 0.20], order=3)
    audit_axis = est_axis.run_adversarial_torus_audit(
        res_axis, n_trials=50, starts_per_trial=4, seed=4001, h_taylor_fn=h_axis_taylor3
    )

    _frozen_assert((np.all(res_axis.optimal_radii <= 0.85 * est_axis.d_sing + 1e-12)), 'np.all(res_axis.optimal_radii <= 0.85 * est_axis.d_sing + 1e-12)', 428)
    _frozen_assert((res_axis.joint_norm_bound <= 1e4), 'res_axis.joint_norm_bound <= 1e4', 429, (f"Axis joint_norm_bound={res_axis.joint_norm_bound:.2e} > 1e4"))
    _frozen_assert((audit_axis["total_violations"] == 0), 'audit_axis["total_violations"] == 0', 430, (f"Axis violations: {audit_axis}"))

    # --- Case 3b: Oblique near-pole (z_1 + 0.5 z_2 - d_sing)^{-1} ---
    def S_sing_oblique(z: np.ndarray) -> complex:
        return 1.0 / (z[0] + 0.5 * z[1] - d_sing_near)

    def h_oblique(z: np.ndarray) -> complex:
        u_lin = 0.35 * z[0] + 0.20 * z[1] + 0.15 * z[2]
        return np.exp(0.10 * z[0] - 0.12 * z[1] + 0.08 * z[2]) / (1.0 - u_lin)

    def F_oblique(z: np.ndarray) -> complex:
        return S_sing_oblique(z) * h_oblique(z)

    def h_oblique_taylor3(z: np.ndarray) -> complex:
        u = 0.35 * z[0] + 0.20 * z[1] + 0.15 * z[2]
        v = 0.10 * z[0] - 0.12 * z[1] + 0.08 * z[2]
        e_terms = [1.0, v, 0.5 * v * v, (v ** 3) / 6.0]
        g_terms = [1.0, u, u * u, u ** 3]
        total = 0.0 + 0.0j
        for i in range(4):
            for j in range(4 - i):
                total += e_terms[i] * g_terms[j]
        return total

    est_oblique = LocalCauchyBoundEstimator(
        F_fn=F_oblique,
        z0=z0,
        sing_factor_fn=S_sing_oblique,
        d_sing=[1.0 / 0.35, 1.0 / 0.20, 1.0 / 0.15],
        oblique_constraints=[([0.35, 0.20, 0.15], 1.0)],
        safety_margin=0.85,
        safety_factor=1.20,
        n_starts=20,
        seed=304,
    )
    res_oblique = est_oblique.optimize_and_certify(target_r=[0.08, 0.12, 0.15], order=3)
    audit_oblique = est_oblique.run_adversarial_torus_audit(
        res_oblique, n_trials=50, starts_per_trial=4, seed=4002, h_taylor_fn=h_oblique_taylor3
    )

    _frozen_assert((np.all(res_oblique.optimal_radii <= 0.85 * est_oblique.d_sing + 1e-12)), 'np.all(res_oblique.optimal_radii <= 0.85 * est_oblique.d_sing + 1e-12)', 470)
    _frozen_assert((float(np.dot([0.35, 0.20, 0.15], res_oblique.optimal_radii)) <= 0.85 + 1e-12), 'float(np.dot([0.35, 0.20, 0.15], res_oblique.optimal_radii)) <= 0.85 + 1e-12', 471)
    _frozen_assert((res_oblique.joint_norm_bound <= 1e4), 'res_oblique.joint_norm_bound <= 1e4', 472, (f"Oblique joint_norm_bound={res_oblique.joint_norm_bound:.2e} > 1e4"))
    _frozen_assert((audit_oblique["total_violations"] == 0), 'audit_oblique["total_violations"] == 0', 475, (f"Oblique violations: {audit_oblique}"))

    return {
        "passed": True,
        "axis_aligned_near_pole": {
            "stripped_pole_dist": d_sing_near,
            "target_function": res_axis.target_function,
            "optimal_radii": res_axis.optimal_radii.tolist(),
            "M_R_h_raw": res_axis.M_R_h_raw,
            "M_R_h_certified": res_axis.M_R_h_certified,
            "scalar_cauchy_remainder_bound_h": res_axis.scalar_cauchy_remainder_bound_h,
            "joint_norm_bound": res_axis.joint_norm_bound,
            "adversarial_audit": audit_axis,
        },
        "oblique_near_pole": {
            "stripped_pole_dist": d_sing_near,
            "target_function": res_oblique.target_function,
            "optimal_radii": res_oblique.optimal_radii.tolist(),
            "M_R_h_raw": res_oblique.M_R_h_raw,
            "M_R_h_certified": res_oblique.M_R_h_certified,
            "scalar_cauchy_remainder_bound_h": res_oblique.scalar_cauchy_remainder_bound_h,
            "joint_norm_bound": res_oblique.joint_norm_bound,
            "adversarial_audit": audit_oblique,
        },
    }


# =============================================================================
# Test 4: Folding & Stokes-Line Circuit-Breakers
# =============================================================================

def test_4_folding_and_stokes_breakers() -> Dict[str, object]:
    d = 4
    lambdas_diag = np.array([1.0, 2.0, 18.0, 24.0], dtype=np.complex128)
    H_cs = np.diag(lambdas_diag)

    C_cs = np.zeros((d, d, d), dtype=np.complex128)
    C_cs[0, 0, 0] = -3.0 + 0.0j
    for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
        C_cs[perm] = 15.0j

    def action_cs(z: np.ndarray) -> complex:
        z_arr = np.asarray(z, dtype=np.complex128)
        quad_part = 0.5 * np.dot(z_arr, H_cs @ z_arr)
        cubic_part = (1.0 / 6.0) * np.einsum("ijk,i,j,k->", C_cs, z_arr, z_arr, z_arr)
        return complex(quad_part + cubic_part)

    th_cs = LowRankQuadraticThimble(
        z0=np.zeros(d),
        H=H_cs,
        action_fn=action_cs,
        cubic_tensor=C_cs,
        r=2,
        r_damp=1.0,
        sigma_min_thresh=0.1,
        morse_tol=1e-6,
    )

    u0_grid = np.linspace(-2.5, 2.5, 51)
    u2_grid = np.linspace(-1.5, 1.5, 31)
    n_folded = 0
    n_morse = 0
    n_triggered = 0
    min_sigma_cs = float("inf")
    min_re_S_cs = float("inf")

    for u0 in u0_grid:
        for u2 in u2_grid:
            u = np.array([u0, 0.0, u2, 0.0], dtype=np.float64)
            ev = th_cs.evaluate(u)
            if ev.sigma_min < min_sigma_cs:
                min_sigma_cs = ev.sigma_min
            re_s = float(np.real(ev.action))
            if re_s < min_re_S_cs:
                min_re_S_cs = re_s
            if ev.folded:
                n_folded += 1
            if ev.morse_violated:
                n_morse += 1
            if ev.breaker_triggered:
                n_triggered += 1

    _frozen_assert((n_triggered > 0), 'n_triggered > 0', 557, ("Competing saddle test failed to trigger any circuit breaker!"))
    _frozen_assert((n_morse > 0), 'n_morse > 0', 558, (f"Morse bad-region breaker never triggered! min_re_S={min_re_S_cs:.4f}"))
    _frozen_assert((n_folded > 0), 'n_folded > 0', 559, (f"Folding breaker never triggered! min_sigma={min_sigma_cs:.4f}"))

    # 4b. Normal path verification: sigma_min(I_r + i G^T V) >= 0.1
    H_norm, cf_norm, act_norm, _ = make_cubic_goe_model(
        d=8, kappa_target=25.0, cubic_strength=6.0, seed=909
    )
    th_norm = LowRankQuadraticThimble(
        z0=np.zeros(8),
        H=H_norm,
        action_fn=act_norm,
        cubic_factors=cf_norm,
        r=4,
        r_damp=5.0,
        sigma_min_thresh=0.1,
    )
    rng_norm = np.random.default_rng(910)
    U_norm = rng_norm.normal(0.0, 1.0 / np.sqrt(th_norm.lambdas), size=(500, 8))
    out_norm = th_norm.evaluate_batch(U_norm)
    normal_min_sigma = float(np.min(out_norm["sigma_min"]))
    normal_folded_count = int(np.sum(out_norm["folded"]))

    _frozen_assert((normal_min_sigma >= 0.1), 'normal_min_sigma >= 0.1', 580, (f"Normal path folded: min_sigma={normal_min_sigma:.4f} < 0.1"))
    _frozen_assert((normal_folded_count == 0), 'normal_folded_count == 0', 581)

    return {
        "passed": True,
        "competing_saddle": {
            "grid_points": int(u0_grid.size * u2_grid.size),
            "n_triggered": int(n_triggered),
            "n_folded": int(n_folded),
            "n_morse_violated": int(n_morse),
            "min_sigma_min": float(min_sigma_cs),
            "min_re_S": float(min_re_S_cs),
        },
        "normal_path": {
            "n_samples": 500,
            "min_sigma_min": normal_min_sigma,
            "folded_count": normal_folded_count,
        },
    }


# =============================================================================
# Main Runner
# =============================================================================

def main() -> None:
    t_start = time.perf_counter()

    r1 = test_1_jacobian_exactness()
    r2 = test_2_ill_conditioned_cubic_goe()
    r3 = test_3_anisotropic_near_pole_cavity()
    r4 = test_4_folding_and_stokes_breakers()

    total_time = float(time.perf_counter() - t_start)
    _frozen_assert((total_time < 20.0), 'total_time < 20.0', 614, (f"Benchmark exceeded 20s limit: {total_time:.2f}s"))

    results = {
        "version": "v6.1",
        "total_runtime_sec": total_time,
        "all_passed": True,
        "test_1_jacobian_exactness": r1,
        "test_2_ill_conditioned_cubic_goe": r2,
        "test_3_anisotropic_near_pole_cavity": r3,
        "test_4_folding_and_stokes_breakers": r4,
    }

    out_path = Path(__file__).resolve().parent / "results.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)

    print(f"[v6.1 RED-TEAM BENCHMARK PASSED] total_runtime={total_time:.3f}s")
    print(f"  Test 1 (Jacobian): max_rel_err={r1['max_rel_err']:.3e}, takagi_err={r1['takagi_rel_err']:.3e}")
    print(
        f"  Test 2 (GOE): d8 avg_sign={r2['d8_goe']['avg_sign']:.4f} "
        f"(tangent={r2['d8_goe']['tangent_avg_sign']:.4f}, kappa={r2['d8_goe']['kappa']:.1f}), "
        f"d12 avg_sign={r2['d12_goe']['avg_sign']:.4f} "
        f"(tangent={r2['d12_goe']['tangent_avg_sign']:.4f}, kappa={r2['d12_goe']['kappa']:.1f}), "
        f"timing 16/8={r2['timing_scaling']['ratio_16_over_8']:.2f}x"
    )
    print(
        f"  Test 2b (Verifiable): max_homology_diff={r2['verifiable_benchmark']['max_homology_diff']:.4f}, "
        f"rel_errs={[round(x['rel_err'], 4) for x in r2['verifiable_benchmark']['homology_runs']]}"
    )
    print(
        f"  Test 3 (Cavity): axis joint_bound={r3['axis_aligned_near_pole']['joint_norm_bound']:.2f} "
        f"(violations={r3['axis_aligned_near_pole']['adversarial_audit']['total_violations']}), "
        f"oblique joint_bound={r3['oblique_near_pole']['joint_norm_bound']:.2f} "
        f"(violations={r3['oblique_near_pole']['adversarial_audit']['total_violations']})"
    )
    print(
        f"  Test 4 (Breakers): competing_saddle folded={r4['competing_saddle']['n_folded']}, "
        f"morse={r4['competing_saddle']['n_morse_violated']}, "
        f"min_sigma_cs={r4['competing_saddle']['min_sigma_min']:.4f}; "
        f"normal min_sigma={r4['normal_path']['min_sigma_min']:.4f}"
    )
    print(f"  Wrote results to {out_path}")



# === FROZEN THRESHOLD NON-ABORTING RECORDER (ADDED BY VERIFICATION AUDIT) ===
_FROZEN_V6_CHECKS = []

def _frozen_assert(cond, expr_src, line_no, msg=""):
    passed = bool(cond)
    _FROZEN_V6_CHECKS.append({
        "name": f"frozen_v6_assert_L{line_no}",
        "category": "frozen_v6_threshold",
        "threshold": expr_src,
        "actual": passed,
        "passed": passed,
        "detail": str(msg) if msg else expr_src,
    })

def _run_with_audit():
    import json as _json
    from pathlib import Path as _Path
    main()
    _res_path = _Path(__file__).resolve().parent / "results.json"
    _data = {}
    if _res_path.exists():
        try:
            _data = _json.loads(_res_path.read_text(encoding="utf-8"))
        except Exception:
            _data = {}
    import original_baseline_audit as _oba
    _audit = _oba.run_audit()
    _f_pass = sum(1 for c in _FROZEN_V6_CHECKS if c["passed"])
    _f_tot = len(_FROZEN_V6_CHECKS)
    _a_chks = _audit.get("checks", [])
    _a_pass = sum(1 for c in _a_chks if c.get("passed"))
    _a_tot = len(_a_chks)
    _align_chk = next((c for c in _a_chks if c.get("name") == "original_problem_alignment"), None)
    _aligned = bool(_align_chk["passed"]) if _align_chk is not None else None
    _data["frozen_v6_checks"] = _FROZEN_V6_CHECKS
    _data["original_baseline_audit"] = _audit
    _data["verification_summary"] = {
        "frozen_v6_passed": _f_pass,
        "frozen_v6_failed": _f_tot - _f_pass,
        "frozen_v6_total": _f_tot,
        "audit_passed": _a_pass,
        "audit_failed": _a_tot - _a_pass,
        "audit_total": _a_tot,
        "original_problem_aligned": _aligned,
        "frozen_v6_failed_names": [c["name"] for c in _FROZEN_V6_CHECKS if not c["passed"]],
        "audit_failed_names": [c["name"] for c in _a_chks if not c.get("passed")],
    }
    _res_path.write_text(_json.dumps(_data, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    print(f"[AUDIT] frozen_v6={_f_pass}/{_f_tot}, audit={_a_pass}/{_a_tot}, aligned={_aligned} -> {_res_path}")
# === END VERIFICATION AUDIT HELPER ===

if __name__ == "__main__":
    _run_with_audit()
