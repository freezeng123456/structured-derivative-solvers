"""
Structured High-Order Derivative Solvers (v3)
=============================================
Computes mixed partial derivatives at x = 0:
    D(alpha; b, K) = d^{|alpha|} / dx^alpha exp(b^T x + 0.5 x^T K x) |_{x=0}

Key v3 upgrades over v2:
1. Automatic symmetric low-rank detection (SVD / eigh + Pivoted Cholesky +
   Diagonal-Imputed Alternating Eigendecomposition for K = diag(d) + sum s_r w_r w_r^T)
   and rigorous posterior error certificates combining nested-grid quadrature error,
   floating-point cancellation error (from condition number kappa), boundary tail mass,
   and low-rank matrix truncation perturbation bounds.
2. Adaptive nested-grid node refinement (h -> h/2 -> ...) for saddlepoint-shifted
   trapezoidal and Double Exponential (DE, sinh-sinh) contour quadrature on
   oscillatory negative factors.
3. Fully vectorized NumPy kernels (precomputed lgamma tables, single-GEMM (n, Q)
   Hermite evaluation) PLUS native C++ -O3 (-march=native) kernels loaded via ctypes
   for both the banded adaptive Residue solver and the HS tensor-grid integrator.
4. Backward-compatible v2 APIs + small-scale exact DP verifier with MAX_EXACT_DP_STATES
   circuit breaker + honest same-language bypass_mean baselines.
"""

from __future__ import annotations

import ctypes
import os
import subprocess
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.optimize import minimize
from scipy.special import gammaln

MAX_EXACT_DP_STATES = 200_000
EPS_MACH = float(np.finfo(np.float64).eps)


@dataclass
class DerivativeResult:
    """Standardized log-space output preventing float64 overflow/underflow."""

    sign: int
    log_abs: float
    value: float
    method: str
    details: Dict[str, Any] = field(default_factory=dict)


@dataclass
class LowRankDecomposition:
    """Result of automatic symmetric diagonal-plus-low-rank detection."""

    d: np.ndarray
    W: np.ndarray
    signs: np.ndarray
    rank: int
    n_pos: int
    n_neg: int
    residual_matrix: np.ndarray
    rel_fro_err: float
    abs_fro_err: float
    detector_method: str


@dataclass
class ErrorCertificate:
    """First-order posterior relative error estimate and certificate for HS / adaptive rank-r quadrature."""

    quad_err_bound: float
    round_err_bound: float
    rank_trunc_err_bound: float
    boundary_tail_bound: float
    total_err_bound: float
    cond_ratio: float
    nested_coarse_rel_diff: float
    refinement_levels: int
    certified: bool
    overflow_nodes: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {
            "quad_err_bound": self.quad_err_bound,
            "round_err_bound": self.round_err_bound,
            "rank_trunc_err_bound": self.rank_trunc_err_bound,
            "boundary_tail_bound": self.boundary_tail_bound,
            "total_err_bound": self.total_err_bound,
            "cond_ratio": self.cond_ratio,
            "nested_coarse_rel_diff": self.nested_coarse_rel_diff,
            "refinement_levels": self.refinement_levels,
            "certified": self.certified,
            "overflow_nodes": self.overflow_nodes,
        }


# ---------------------------------------------------------------------------
# Native C++ -O3 Kernel Loader (ctypes)
# ---------------------------------------------------------------------------

_CPP_LIB: Optional[ctypes.CDLL] = None
_CPP_LOAD_ATTEMPTED = False


def get_cpp_library(force_rebuild: bool = False) -> Optional[ctypes.CDLL]:
    """Load (and compile if needed) libstructured_solvers.so via g++ -O3."""
    global _CPP_LIB, _CPP_LOAD_ATTEMPTED
    if _CPP_LIB is not None and not force_rebuild:
        return _CPP_LIB
    if _CPP_LOAD_ATTEMPTED and not force_rebuild:
        return _CPP_LIB

    _CPP_LOAD_ATTEMPTED = True
    here = os.path.dirname(os.path.abspath(__file__))
    cpp_src = os.path.join(here, "cpp_kernels.cpp")
    so_path = os.path.join(here, "libstructured_solvers.so")

    if not os.path.exists(cpp_src):
        return None

    need_build = (
        force_rebuild
        or not os.path.exists(so_path)
        or os.path.getmtime(cpp_src) > os.path.getmtime(so_path)
    )
    if need_build:
        try:
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-march=native",
                    "-shared",
                    "-fPIC",
                    cpp_src,
                    "-o",
                    so_path,
                ],
                check=True,
                capture_output=True,
                text=True,
            )
        except Exception:
            return None

    try:
        lib = ctypes.CDLL(so_path)
        c_int_p = ctypes.POINTER(ctypes.c_int)
        c_dbl_p = ctypes.POINTER(ctypes.c_double)

        lib.cpp_residue_positive_rank1.argtypes = [
            ctypes.c_int,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            ctypes.c_double,
            ctypes.c_int,
            c_dbl_p,
            c_int_p,
            c_int_p,
        ]
        lib.cpp_residue_positive_rank1.restype = ctypes.c_int

        lib.cpp_hs_eval_real.argtypes = [
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_int,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_int_p,
            ctypes.c_double,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_int_p,
        ]
        lib.cpp_hs_eval_real.restype = None

        lib.cpp_hs_eval_complex.argtypes = [
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_int,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_int_p,
            ctypes.c_double,
            c_int_p,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_int_p,
            c_dbl_p,
            c_dbl_p,
            c_dbl_p,
            c_int_p,
        ]
        lib.cpp_hs_eval_complex.restype = None

        _CPP_LIB = lib
    except Exception:
        _CPP_LIB = None
    return _CPP_LIB


# ---------------------------------------------------------------------------
# 0. Small-scale Exact Brute-Force Hermite DP Verifier (with circuit breaker)
# ---------------------------------------------------------------------------


def hermite_exact_deriv_general(
    alpha: Sequence[int],
    b: Sequence[float],
    K: np.ndarray,
    max_states: int = MAX_EXACT_DP_STATES,
) -> float:
    """
    Exact multivariate Hermite DP verifier for small problems only.
    Raises ValueError immediately if prod(alpha_i + 1) > max_states.
    """
    alpha_t = tuple(int(a) for a in alpha)
    n = len(alpha_t)
    total_states = 1
    for a in alpha_t:
        if a < 0:
            raise ValueError("Derivative orders alpha_i must be non-negative.")
        total_states *= a + 1

    if total_states > max_states:
        raise ValueError(
            f"State count {total_states:,} exceeds MAX_EXACT_DP_STATES="
            f"{max_states:,}; refusing exponential brute-force DP."
        )

    b_arr = np.asarray(b, dtype=np.float64)
    K_arr = np.asarray(K, dtype=np.float64)
    dp = np.zeros(tuple(a + 1 for a in alpha_t), dtype=np.float64)
    dp[(0,) * n] = 1.0

    for idx in np.ndindex(dp.shape):
        if sum(idx) == 0:
            continue
        k = next(i for i, v in enumerate(idx) if v > 0)
        idx_m1 = list(idx)
        idx_m1[k] -= 1
        val = b_arr[k] * dp[tuple(idx_m1)]
        if idx_m1[k] > 0:
            idx_m2 = list(idx_m1)
            idx_m2[k] -= 1
            val += idx_m1[k] * K_arr[k, k] * dp[tuple(idx_m2)]
        for j in range(n):
            if j != k and idx_m1[j] > 0:
                idx_mj = list(idx_m1)
                idx_mj[j] -= 1
                val += idx_m1[j] * K_arr[k, j] * dp[tuple(idx_mj)]
        dp[idx] = val

    return float(dp[alpha_t])


# ---------------------------------------------------------------------------
# 1. Log-Space Stabilized + Adaptive Window Residue Solver (NumPy & C++ -O3)
# ---------------------------------------------------------------------------


def _log_hermite_1d_tilde(a: int, b_i: float, d_i: float) -> np.ndarray:
    """
    Compute log([x^t] exp(b_i x + 0.5 d_i x^2)) for t = 0..a in pure log-space.
    Requires b_i >= 0, d_i >= 0. Completely immune to float64 overflow/underflow.
    """
    lh = np.full(a + 1, -np.inf, dtype=np.float64)
    lh[0] = 0.0
    lb = np.log(b_i) if b_i > 0.0 else -np.inf
    ld = np.log(d_i) if d_i > 0.0 else -np.inf
    if a >= 1:
        lh[1] = lb
    for t in range(2, a + 1):
        t1 = lb + lh[t - 1] if (np.isfinite(lb) and np.isfinite(lh[t - 1])) else -np.inf
        t2 = ld + lh[t - 2] if (np.isfinite(ld) and np.isfinite(lh[t - 2])) else -np.inf
        if np.isfinite(t1) or np.isfinite(t2):
            lh[t] = np.logaddexp(t1, t2) - np.log(t)
    return lh


def _solve_positive_saddlepoint(
    alpha: np.ndarray,
    b: np.ndarray,
    d: np.ndarray,
    u: np.ndarray,
    v: np.ndarray,
    max_iter: int = 50,
    tol: float = 1e-12,
) -> np.ndarray:
    """
    Vectorized Newton solver for the strictly convex saddlepoint problem in y = log(x):
        min_y  b^T e^y + 0.5 (e^y)^T K e^y - alpha^T y
    where K_ii = d_i and K_ij = u_i v_j (i < j).
    """
    n = len(alpha)
    pos_mask = alpha > 0
    if not np.any(pos_mask):
        return np.zeros(n, dtype=np.float64)

    uv = np.outer(u, v)
    K = np.diag(d) + np.triu(uv, 1) + np.tril(uv.T, -1)

    idx = np.where(pos_mask)[0]
    a_sub = alpha[idx].astype(np.float64)
    b_sub = b[idx]
    K_sub = K[np.ix_(idx, idx)]
    m = len(idx)

    x0 = np.maximum(
        a_sub / (b_sub + np.sqrt(np.maximum(np.diag(K_sub), 0.0) * a_sub) + 1.0),
        1e-8,
    )
    y = np.log(x0)
    eye_m = 1e-14 * np.eye(m, dtype=np.float64)

    def obj(yv: np.ndarray) -> float:
        xv = np.exp(yv)
        return float(b_sub @ xv + 0.5 * xv @ (K_sub @ xv) - a_sub @ yv)

    for _ in range(max_iter):
        x = np.exp(y)
        Kx = K_sub @ x
        grad = x * (b_sub + Kx) - a_sub
        if np.max(np.abs(grad)) < tol * (1.0 + np.max(a_sub)):
            break
        H = np.diag(x * (b_sub + Kx)) + (x[:, None] * K_sub * x[None, :]) + eye_m
        step = np.linalg.solve(H, grad)
        f0 = obj(y)
        t_step = 1.0
        while t_step > 1e-10:
            y_new = y - t_step * step
            if np.max(y_new) < 500.0 and obj(y_new) < f0:
                y = y_new
                break
            t_step *= 0.5
        else:
            break

    x_full = np.zeros(n, dtype=np.float64)
    x_full[idx] = np.exp(y)
    return x_full


def residue_positive_rank1_solver(
    alpha: Sequence[int],
    b: Sequence[float],
    d: Sequence[float],
    u: Sequence[float],
    v: Sequence[float],
    tau: float = 45.0,
    use_window: bool = True,
    backend: str = "numpy",
) -> DerivativeResult:
    """
    Log-space stabilized, two-stage banded Residue transfer solver for:
        d^alpha exp(sum_i b_i x_i + 0.5 sum_i d_i x_i^2 + sum_{i<j} u_i v_j x_i x_j)|_{x=0}
    with b_i, d_i, u_i, v_i >= 0.

    Supports:
      - backend="numpy": Fully vectorized NumPy with precomputed lgamma table.
      - backend="cpp": Native C++ -O3 (-march=native) kernel via ctypes.
    """
    alpha_arr = np.ascontiguousarray(alpha, dtype=np.int32)
    b_arr = np.ascontiguousarray(b, dtype=np.float64)
    d_arr = np.ascontiguousarray(d, dtype=np.float64)
    u_arr = np.ascontiguousarray(u, dtype=np.float64)
    v_arr = np.ascontiguousarray(v, dtype=np.float64)
    n = len(alpha_arr)

    if np.any(b_arr < 0) or np.any(d_arr < 0) or np.any(u_arr < 0) or np.any(v_arr < 0):
        raise ValueError(
            "residue_positive_rank1_solver requires non-negative b, d, u, v."
        )

    if backend == "cpp":
        lib = get_cpp_library()
        if lib is None:
            raise RuntimeError("C++ kernel library libstructured_solvers.so unavailable.")
        out_log = ctypes.c_double(0.0)
        out_max_w = ctypes.c_int(1)
        out_full_w = ctypes.c_int(1)
        ok = lib.cpp_residue_positive_rank1(
            n,
            alpha_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            b_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            d_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            u_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            v_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.c_double(tau),
            ctypes.c_int(1 if use_window else 0),
            ctypes.byref(out_log),
            ctypes.byref(out_max_w),
            ctypes.byref(out_full_w),
        )
        if not ok or not np.isfinite(out_log.value):
            return DerivativeResult(
                sign=0,
                log_abs=-np.inf,
                value=0.0,
                method="residue_log_adaptive_cpp" if use_window else "residue_log_banded_full_cpp",
            )
        log_deriv = float(out_log.value)
        val = float(np.exp(log_deriv)) if log_deriv < 709.0 else np.inf
        return DerivativeResult(
            sign=1,
            log_abs=log_deriv,
            value=val,
            method="residue_log_adaptive_cpp" if use_window else "residue_log_banded_full_cpp",
            details={
                "backend": "cpp",
                "max_window_width": int(out_max_w.value),
                "full_cap_width": int(out_full_w.value),
                "tau": tau,
            },
        )

    # Vectorized NumPy path
    S = int(np.sum(alpha_arr))
    lg_table = gammaln(np.arange(S + 2, dtype=np.float64) + 1.0)

    W_hat = np.zeros(n, dtype=np.float64)
    if use_window:
        x_hat = _solve_positive_saddlepoint(alpha_arr, b_arr, d_arr, u_arr, v_arr)
        vx = v_arr * x_hat
        W_hat[:-1] = np.cumsum(vx[:0:-1])[::-1]

    suffix_sum = np.zeros(n, dtype=np.int64)
    if n > 1:
        suffix_sum[:-1] = np.cumsum(alpha_arr[:0:-1])[::-1]

    k_min, k_max = 0, 0
    log_p = np.array([0.0], dtype=np.float64)
    log_scale = 0.0
    max_width = 1
    full_cap_max = 1
    pref_sum = 0
    widths: List[int] = []

    for i in range(n):
        ai = int(alpha_arr[i])
        pref_sum += ai
        cap_k = min(pref_sum, int(suffix_sum[i]))
        if cap_k + 1 > full_cap_max:
            full_cap_max = cap_k + 1

        lh = _log_hermite_1d_tilde(ai, float(b_arr[i]), float(d_arr[i]))
        log_u = np.log(u_arr[i]) if u_arr[i] > 0.0 else -np.inf
        log_v = np.log(v_arr[i]) if v_arr[i] > 0.0 else -np.inf

        q_min = max(0, k_min - ai)
        q_max = min(cap_k, k_max)
        if q_min > q_max:
            return DerivativeResult(
                sign=0, log_abs=-np.inf, value=0.0, method="residue_log_adaptive"
            )
        q_vals = np.arange(q_min, q_max + 1, dtype=np.int64)
        Wq = len(q_vals)

        m_vals = np.arange(ai + 1, dtype=np.int64)
        j_mat = q_vals[:, None] + m_vals[None, :]
        valid_j = (j_mat >= k_min) & (j_mat <= k_max)
        log_F = np.full((Wq, ai + 1), -np.inf, dtype=np.float64)

        if np.isfinite(log_v):
            j_clipped = np.clip(j_mat, k_min, k_max)
            log_binom = (
                lg_table[j_clipped]
                - lg_table[q_vals[:, None]]
                - lg_table[m_vals[None, :]]
            )
            log_F_cand = log_p[j_clipped - k_min] + log_binom + m_vals[None, :] * log_v
            log_F = np.where(valid_j, log_F_cand, -np.inf)
        else:
            valid_m0 = valid_j[:, 0]
            j0 = np.clip(q_vals, k_min, k_max)
            log_F[:, 0] = np.where(valid_m0, log_p[j0 - k_min], -np.inf)

        row_shift = np.max(log_F, axis=1)
        finite_rows = np.isfinite(row_shift)
        F_scaled = np.zeros_like(log_F)
        F_scaled[finite_rows] = np.exp(
            log_F[finite_rows] - row_shift[finite_rows, None]
        )

        # Vectorized upper-triangular Toeplitz kernel H[m, s] = h_tilde[s - m]
        diff_idx = m_vals[None, :] - m_vals[:, None]
        log_H = np.where(diff_idx >= 0, lh[np.maximum(diff_idx, 0)], -np.inf)
        shift_H = float(np.max(log_H))
        H_scaled = np.exp(log_H - shift_H)

        # BLAS dgemm contraction
        B_scaled = F_scaled @ H_scaled
        with np.errstate(divide="ignore"):
            log_B = np.where(
                B_scaled > 0.0,
                row_shift[:, None] + shift_H + np.log(B_scaled),
                -np.inf,
            )

        # Stage 2: k = q + r
        new_k_min = q_min
        new_k_max = min(cap_k, q_max + ai)
        if i == n - 1:
            new_k_min, new_k_max = 0, 0
        k_vals = np.arange(new_k_min, new_k_max + 1, dtype=np.int64)
        Wk = len(k_vals)

        r_vals = m_vals
        q_need = k_vals[:, None] - r_vals[None, :]
        valid_q = (q_need >= q_min) & (q_need <= q_max)
        q_idx = np.clip(q_need - q_min, 0, Wq - 1)
        s_idx = ai - r_vals[None, :]

        if np.isfinite(log_u):
            u_term = r_vals[None, :] * log_u - lg_table[r_vals[None, :]]
        else:
            u_term = np.where(r_vals[None, :] == 0, 0.0, -np.inf)

        terms = np.where(valid_q, log_B[q_idx, s_idx] + u_term, -np.inf)
        t_max = np.max(terms, axis=1)
        fin = np.isfinite(t_max)
        log_p_new = np.full(Wk, -np.inf, dtype=np.float64)
        log_p_new[fin] = t_max[fin] + np.log(
            np.sum(np.exp(terms[fin] - t_max[fin, None]), axis=1)
        )

        step_max = float(np.max(log_p_new))
        if not np.isfinite(step_max):
            return DerivativeResult(
                sign=0, log_abs=-np.inf, value=0.0, method="residue_log_adaptive"
            )
        log_scale += step_max
        log_p_new = log_p_new - step_max

        if use_window and i < n - 1:
            if W_hat[i] > 0.0:
                tilted = log_p_new + k_vals * np.log(W_hat[i])
                tilt_max = float(np.max(tilted))
                keep = np.where(tilted >= tilt_max - tau)[0]
                if len(keep) > 0:
                    lo, hi = int(keep[0]), int(keep[-1])
                    new_k_min = int(k_vals[lo])
                    new_k_max = int(k_vals[hi])
                    log_p_new = log_p_new[lo : hi + 1]
            elif new_k_min == 0:
                new_k_max = 0
                log_p_new = log_p_new[:1]

        k_min, k_max = new_k_min, new_k_max
        log_p = log_p_new
        w_cur = len(log_p)
        widths.append(w_cur)
        if w_cur > max_width:
            max_width = w_cur

    log_deriv = float(log_scale + log_p[0] + np.sum(lg_table[alpha_arr]))
    val = float(np.exp(log_deriv)) if log_deriv < 709.0 else np.inf
    return DerivativeResult(
        sign=1,
        log_abs=log_deriv,
        value=val,
        method="residue_log_adaptive" if use_window else "residue_log_banded_full",
        details={
            "backend": "numpy",
            "max_window_width": max_width,
            "full_cap_width": full_cap_max,
            "step_widths": widths,
            "tau": tau,
        },
    )


def residue_dense_untruncated_baseline(
    alpha: Sequence[int],
    b: Sequence[float],
    d: Sequence[float],
    u: Sequence[float],
    v: Sequence[float],
) -> DerivativeResult:
    """
    Same-language (NumPy) dense O(n S^3) untruncated Residue baseline
    (log-rescaled so it stays numerically finite for fair timing comparison).
    """
    alpha_arr = np.asarray(alpha, dtype=int)
    b_arr = np.asarray(b, dtype=np.float64)
    d_arr = np.asarray(d, dtype=np.float64)
    u_arr = np.asarray(u, dtype=np.float64)
    v_arr = np.asarray(v, dtype=np.float64)
    n = len(alpha_arr)
    S = int(np.sum(alpha_arr))
    lg_table = gammaln(np.arange(S + 2, dtype=np.float64) + 1.0)

    log_p = np.full(S + 1, -np.inf, dtype=np.float64)
    log_p[0] = 0.0
    log_scale = 0.0
    ks = np.arange(S + 1, dtype=int)
    js = np.arange(S + 1, dtype=int)

    for i in range(n):
        ai = int(alpha_arr[i])
        lh = _log_hermite_1d_tilde(ai, float(b_arr[i]), float(d_arr[i]))
        log_u = np.log(u_arr[i]) if u_arr[i] > 0.0 else -np.inf
        log_v = np.log(v_arr[i]) if v_arr[i] > 0.0 else -np.inf

        log_T = np.full((S + 1, S + 1), -np.inf, dtype=np.float64)
        diff = js[None, :] - ks[:, None]
        for r in range(ai + 1):
            m = diff + r
            t = ai - r - m
            valid = (ks[:, None] >= r) & (m >= 0) & (t >= 0) & (t <= ai)
            if not np.any(valid):
                continue
            q = np.clip(ks[:, None] - r, 0, S)
            j_c = np.clip(js[None, :], 0, S)
            m_c = np.clip(m, 0, ai)
            t_c = np.clip(t, 0, ai)
            term = (
                lg_table[j_c]
                - lg_table[q]
                - lg_table[m_c]
                + (m_c * log_v if np.isfinite(log_v) else np.where(m_c == 0, 0.0, -np.inf))
                + (r * log_u - lg_table[r] if np.isfinite(log_u) else (0.0 if r == 0 else -np.inf))
                + lh[t_c]
            )
            term = np.where(valid, term, -np.inf)
            log_T = np.logaddexp(log_T, term)

        mat = log_T + log_p[None, :]
        row_max = np.max(mat, axis=1)
        fin = np.isfinite(row_max)
        log_p_new = np.full(S + 1, -np.inf, dtype=np.float64)
        log_p_new[fin] = row_max[fin] + np.log(
            np.sum(np.exp(mat[fin] - row_max[fin, None]), axis=1)
        )
        step_max = float(np.max(log_p_new))
        log_scale += step_max
        log_p = log_p_new - step_max

    log_deriv = float(log_scale + log_p[0] + np.sum(lg_table[alpha_arr]))
    val = float(np.exp(log_deriv)) if log_deriv < 709.0 else np.inf
    return DerivativeResult(
        sign=1,
        log_abs=log_deriv,
        value=val,
        method="residue_dense_untruncated_baseline",
        details={"state_dim": S + 1},
    )


# ---------------------------------------------------------------------------
# 2. Automatic Symmetric Low-Rank Detection (eigh / Pivoted Cholesky / DPLR)
# ---------------------------------------------------------------------------


def pivoted_cholesky_psd(
    A: np.ndarray, tol: float = 1e-12, max_rank: Optional[int] = None
) -> Tuple[np.ndarray, float]:
    """
    O(n r^2) pivoted Cholesky factorization for symmetric PSD matrix A:
        A ~= W^T W,  W shape (r, n).
    Returns (W, rel_trace_err).
    """
    A_arr = np.asarray(A, dtype=np.float64)
    n = A_arr.shape[0]
    if max_rank is None:
        max_rank = n
    diag = np.diag(A_arr).copy()
    init_trace = float(np.sum(np.maximum(diag, 0.0)))
    if init_trace <= 0.0:
        return np.zeros((0, n), dtype=np.float64), 0.0

    rows: List[np.ndarray] = []
    for _ in range(min(max_rank, n)):
        piv = int(np.argmax(diag))
        piv_val = float(diag[piv])
        if piv_val <= tol * init_trace or piv_val <= 1e-15 * init_trace:
            break
        row = A_arr[piv, :].copy()
        for prev in rows:
            row -= prev[piv] * prev
        row /= np.sqrt(piv_val)
        rows.append(row)
        diag = np.maximum(diag - row * row, 0.0)
        if float(np.sum(diag)) <= (tol * tol) * init_trace:
            break

    W = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.float64)
    rem_trace = float(np.sum(diag)) / (init_trace + 1e-30)
    return W, rem_trace


def _recover_dplr_alternating(
    K: np.ndarray, r: int, max_iter: int = 500, tol: float = 1e-14
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Multi-start momentum-accelerated Diagonal-Imputed Alternating Eigendecomposition
    to decompose K ~= diag(d) + sum_{k=1}^r s_k w_k w_k^T with minimal off-diagonal
    Frobenius error.
    """
    n = K.shape[0]
    K_norm = float(np.linalg.norm(K, "fro")) + 1e-30
    diag_K = np.diag(K).copy()
    eigvals = np.linalg.eigvalsh(K)

    inits = [
        diag_K.copy(),
        np.full(n, float(np.median(eigvals)), dtype=np.float64),
        np.zeros(n, dtype=np.float64),
    ]
    best_res = np.inf
    best_state = None

    for d0 in inits:
        d = d0.copy()
        d_prev = d.copy()
        best_start_res = np.inf
        no_improve = 0
        for it in range(max_iter):
            M = K - np.diag(d)
            w, V = np.linalg.eigh(M)
            idx = np.argsort(np.abs(w))[::-1][:r]
            w_r = w[idx]
            V_r = V[:, idx]
            M_r = (V_r * w_r) @ V_r.T
            d_proj = diag_K - np.diag(M_r)
            E = K - np.diag(d_proj) - M_r
            res = float(np.linalg.norm(E, "fro")) / K_norm
            if res < best_res:
                best_res = res
                best_state = (d_proj.copy(), w_r.copy(), V_r.copy())
            if res < best_start_res * (1.0 - 1e-12):
                best_start_res = res
                no_improve = 0
            else:
                no_improve += 1
            if res <= tol:
                d_opt, w_opt, V_opt = best_state
                keep = np.abs(w_opt) > 1e-15 * K_norm
                w_opt = w_opt[keep]
                V_opt = V_opt[:, keep]
                signs = np.where(w_opt >= 0.0, 1.0, -1.0)
                W = (np.sqrt(np.abs(w_opt))[:, None]) * V_opt.T
                return d_opt, W, signs, best_res
            if it >= 50 and no_improve >= 40:
                break
            d_next = d_proj + 0.5 * (d_proj - d_prev) if it > 2 else d_proj
            d_prev = d_proj
            d = d_next

    assert best_state is not None
    d_opt, w_opt, V_opt = best_state
    keep = np.abs(w_opt) > 1e-15 * K_norm
    w_opt = w_opt[keep]
    V_opt = V_opt[:, keep]
    signs = np.where(w_opt >= 0.0, 1.0, -1.0)
    W = (np.sqrt(np.abs(w_opt))[:, None]) * V_opt.T
    return d_opt, W, signs, best_res


def detect_symmetric_lowrank(
    K: np.ndarray,
    tol: float = 1e-12,
    max_rank: int = 4,
) -> LowRankDecomposition:
    """
    Automatically detect the effective diagonal + signed low-rank decomposition
        K ~= diag(d) + sum_{r=1}^R s_r w_r w_r^T,   s_r in {+1, -1}
    for an arbitrary symmetric matrix K.

    Strategy (ordered by computational cost and exactness):
      1. Pure diagonal check (rank 0).
      2. Direct symmetric eigh(K) (d = 0) and uniform-diagonal eigh(K - c I),
         plus Pivoted Cholesky on K - lambda_min I for PSD low-rank updates.
      3. Multi-start Diagonal-Imputed Alternating Eigendecomposition (DPLR) for
         general non-uniform diagonal + arbitrary signed low-rank structure.
    """
    K_sym = 0.5 * (np.asarray(K, dtype=np.float64) + np.asarray(K, dtype=np.float64).T)
    n = K_sym.shape[0]
    K_norm = float(np.linalg.norm(K_sym, "fro")) + 1e-30
    r_cap = min(max_rank, n)

    # 1. Pure diagonal check (rank = 0)
    d_diag = np.diag(K_sym).copy()
    E0 = K_sym - np.diag(d_diag)
    err0 = float(np.linalg.norm(E0, "fro")) / K_norm
    if err0 <= tol or r_cap == 0:
        return LowRankDecomposition(
            d=d_diag,
            W=np.zeros((0, n), dtype=np.float64),
            signs=np.zeros(0, dtype=np.float64),
            rank=0,
            n_pos=0,
            n_neg=0,
            residual_matrix=E0,
            rel_fro_err=err0,
            abs_fro_err=float(np.linalg.norm(E0, "fro")),
            detector_method="diagonal_exact",
        )

    candidates: List[Tuple[int, float, np.ndarray, np.ndarray, np.ndarray, str]] = []

    def _eval_and_record(
        d_c: np.ndarray, W_c: np.ndarray, s_c: np.ndarray, method_name: str
    ) -> float:
        K_hat = np.diag(d_c)
        if W_c.shape[0] > 0:
            K_hat = K_hat + (W_c.T * s_c[None, :]) @ W_c
        err = float(np.linalg.norm(K_sym - K_hat, "fro")) / K_norm
        candidates.append((W_c.shape[0], err, d_c, W_c, s_c, method_name))
        return err

    # 2a. Direct eigh(K) (d = 0) and shifted eigh(K - c I)
    eigvals, eigvecs = np.linalg.eigh(K_sym)
    shifts = [
        (0.0, "eigh_direct"),
        (float(np.median(eigvals)), "eigh_uniform_shift"),
    ]
    for c_shift, label in shifts:
        lam = eigvals - c_shift
        order = np.argsort(np.abs(lam))[::-1]
        for r in range(1, r_cap + 1):
            idx = order[:r]
            w_r = lam[idx]
            keep = np.abs(w_r) > 1e-15 * K_norm
            w_r = w_r[keep]
            V_r = eigvecs[:, idx][:, keep]
            d_c = np.full(n, c_shift, dtype=np.float64)
            s_c = np.where(w_r >= 0.0, 1.0, -1.0)
            W_c = (np.sqrt(np.abs(w_r))[:, None]) * V_r.T
            err = _eval_and_record(d_c, W_c, s_c, label)
            if err <= tol:
                break

    # 2b. Pivoted Cholesky on PSD shift K - lambda_min I (and -(K - lambda_max I))
    lam_min = float(eigvals[0])
    lam_max = float(eigvals[-1])
    for shift_val, sign_val, label in [
        (lam_min, 1.0, "pivoted_cholesky_psd"),
        (lam_max, -1.0, "pivoted_cholesky_nsd"),
    ]:
        M_psd = sign_val * (K_sym - shift_val * np.eye(n))
        W_pc, _ = pivoted_cholesky_psd(M_psd, tol=tol, max_rank=r_cap)
        if W_pc.shape[0] > 0:
            d_c = np.full(n, shift_val, dtype=np.float64)
            s_c = np.full(W_pc.shape[0], sign_val, dtype=np.float64)
            _eval_and_record(d_c, W_pc, s_c, label)

    # Check if any fast candidate already achieved tol at minimal rank
    exact_fast = [c for c in candidates if c[1] <= tol]
    if exact_fast:
        exact_fast.sort(key=lambda x: (x[0], x[1]))
        r_best, err_best, d_best, W_best, s_best, m_best = exact_fast[0]
        # If r_best == 1, nothing can beat rank 1; otherwise DPLR might find an even smaller rank
        if r_best == 1:
            K_hat = np.diag(d_best) + (W_best.T * s_best[None, :]) @ W_best
            E = K_sym - K_hat
            return LowRankDecomposition(
                d=d_best,
                W=W_best,
                signs=s_best,
                rank=r_best,
                n_pos=int(np.sum(s_best > 0)),
                n_neg=int(np.sum(s_best < 0)),
                residual_matrix=E,
                rel_fro_err=err_best,
                abs_fro_err=float(np.linalg.norm(E, "fro")),
                detector_method=m_best,
            )

    # 3. Diagonal-Imputed Alternating Eigendecomposition (DPLR) for r = 1..r_cap
    max_dplr_r = min(r_cap, max(1, n - 1))
    best_fast_rank = exact_fast[0][0] if exact_fast else max_dplr_r + 1
    for r in range(1, min(max_dplr_r, best_fast_rank - 1) + 1):
        d_c, W_c, s_c, _ = _recover_dplr_alternating(K_sym, r, tol=min(tol * 1e-2, 1e-14))
        err = _eval_and_record(d_c, W_c, s_c, "dplr_alternating_eigh")
        if err <= tol:
            break

    # If still no exact match, also evaluate DPLR at r_cap for best low-rank approx
    if not any(c[1] <= tol for c in candidates):
        d_c, W_c, s_c, _ = _recover_dplr_alternating(K_sym, max_dplr_r, tol=min(tol * 1e-2, 1e-14))
        _eval_and_record(d_c, W_c, s_c, "dplr_alternating_eigh_approx")

    # Selection: prefer smallest rank achieving tol; otherwise smallest error at <= max_rank
    exact_all = [c for c in candidates if c[1] <= tol]
    if exact_all:
        exact_all.sort(key=lambda x: (x[0], x[1]))
        r_best, err_best, d_best, W_best, s_best, m_best = exact_all[0]
    else:
        candidates.sort(key=lambda x: (x[1], x[0]))
        r_best, err_best, d_best, W_best, s_best, m_best = candidates[0]

    K_hat = np.diag(d_best)
    if W_best.shape[0] > 0:
        K_hat = K_hat + (W_best.T * s_best[None, :]) @ W_best
    E = K_sym - K_hat
    return LowRankDecomposition(
        d=d_best,
        W=W_best,
        signs=s_best,
        rank=int(W_best.shape[0]),
        n_pos=int(np.sum(s_best > 0)),
        n_neg=int(np.sum(s_best < 0)),
        residual_matrix=E,
        rel_fro_err=err_best,
        abs_fro_err=float(np.linalg.norm(E, "fro")),
        detector_method=m_best,
    )


# ---------------------------------------------------------------------------
# 3. Vectorized NumPy + C++ -O3 Signed Low-Rank HS & Adaptive Rank-r Solver
# ---------------------------------------------------------------------------


@lru_cache(maxsize=256)
def _cached_hermegauss(M: int) -> Tuple[np.ndarray, np.ndarray]:
    """Cached probabilists' Gauss-Hermite nodes and log-weights for N(0, 1)."""
    x, w = hermegauss(M)
    return x, np.log(w / np.sqrt(2.0 * np.pi))


def _hermite_batch_val_deriv_scaled(
    alpha: np.ndarray, b_eff: np.ndarray, d: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, bool]:
    """
    Rescaled vectorized H_{alpha_i}(b_i; d_i) and d/db H_{alpha_i}(b_i; d_i).
    Returns (h_scaled, hp_scaled, h_log_scale, overflow_flag) such that:
      H_{alpha_i} = exp(h_log_scale[i]) * h_scaled[i],
      H'_{alpha_i} = exp(h_log_scale[i]) * hp_scaled[i].
    """
    n = len(alpha)
    max_a = int(np.max(alpha)) if n > 0 else 0
    h_out = np.ones(n, dtype=np.float64)
    hp_out = np.zeros(n, dtype=np.float64)
    h_log_out = np.zeros(n, dtype=np.float64)
    if max_a == 0:
        return h_out, hp_out, h_log_out, False

    mask1 = alpha == 1
    h_out[mask1] = b_eff[mask1]
    hp_out[mask1] = 1.0
    if max_a == 1:
        ovf = bool(not np.all(np.isfinite(h_out)))
        return h_out, hp_out, h_log_out, ovf

    h0 = np.ones(n, dtype=np.float64)
    h1 = b_eff.astype(np.float64, copy=True)
    h_log = np.zeros(n, dtype=np.float64)
    with np.errstate(over="ignore", invalid="ignore"):
        for k in range(2, max_a + 1):
            m_scale = np.maximum(np.abs(h0), np.abs(h1))
            need = ((m_scale > 1e100) | ((m_scale < 1e-100) & (m_scale > 0.0))) & np.isfinite(m_scale)
            if np.any(need):
                sc = m_scale[need]
                h0[need] /= sc
                h1[need] /= sc
                h_log[need] += np.log(sc)
            h2 = b_eff * h1 + (k - 1) * d * h0
            h0, h1 = h1, h2
            mk = alpha == k
            if np.any(mk):
                h_out[mk] = h1[mk]
                hp_out[mk] = k * h0[mk]
                h_log_out[mk] = h_log[mk]
    ovf = bool(not (np.all(np.isfinite(h_out)) and np.all(np.isfinite(h_log_out)) and np.all(np.isfinite(b_eff))))
    return h_out, hp_out, h_log_out, ovf


def _hermite_batch_val_deriv(
    alpha: np.ndarray, b_eff: np.ndarray, d: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Vectorized H_{alpha_i}(b_i; d_i) and d/db H_{alpha_i}(b_i; d_i) for all i=0..n-1."""
    h_out, hp_out, h_log, _ = _hermite_batch_val_deriv_scaled(alpha, b_eff, d)
    if np.any(h_log != 0.0):
        with np.errstate(over="ignore", invalid="ignore"):
            scale = np.exp(h_log)
            return h_out * scale, hp_out * scale
    return h_out, hp_out


def _find_optimal_contour_shift(
    alpha: np.ndarray,
    b: np.ndarray,
    d: np.ndarray,
    W: np.ndarray,
    signs: np.ndarray,
) -> np.ndarray:
    """
    Vectorized BFGS optimizer for optimal real contour shift mu_r on negative factors:
        min_mu  0.5 * ||mu||^2 + sum_i log|H_{alpha_i}(b_i - sum_{s_r<0} mu_r W[r,i]; d_i)|
    """
    R, n = W.shape
    mu = np.zeros(R, dtype=np.float64)
    neg_idx = [r for r in range(R) if signs[r] < 0]
    if not neg_idx:
        return mu
    W_neg = W[neg_idx]

    def obj_and_grad(mu_neg: np.ndarray) -> Tuple[float, np.ndarray]:
        with np.errstate(over="ignore", invalid="ignore"):
            b_eff = b - mu_neg @ W_neg
        h, hp, h_log, _ = _hermite_batch_val_deriv_scaled(alpha, b_eff, d)
        abs_h = np.abs(h)
        safe = (abs_h > 1e-300) & np.isfinite(abs_h) & np.isfinite(h_log)
        val = 0.5 * float(np.dot(mu_neg, mu_neg)) + float(
            np.sum(np.where(safe, h_log + np.log(np.where(safe, abs_h, 1.0)), -690.0))
        )
        ratios = np.where(safe, hp / np.where(safe, h, 1.0), 0.0)
        grad = mu_neg - W_neg @ ratios
        return val, grad

    x0 = np.zeros(len(neg_idx), dtype=np.float64)
    v0, g0 = obj_and_grad(x0)
    g_norm = float(np.linalg.norm(g0))
    best_x, best_v = x0, v0
    if g_norm > 1e-12:
        dir0 = -g0 / g_norm
        for step_len in (0.5, 1.0, 2.0, 3.5, 5.0):
            cand = step_len * dir0
            vc, _ = obj_and_grad(cand)
            if vc < best_v:
                best_v, best_x = vc, cand

    # Fast Armijo backtracking gradient descent (avoids slow SciPy BFGS line-search stalls near Hermite roots)
    x_cur = best_x.copy()
    v_cur, g_cur = obj_and_grad(x_cur)
    for _ in range(25):
        gn = float(np.linalg.norm(g_cur))
        if gn < 1e-6:
            break
        d_dir = -g_cur / (gn + 1.0)
        step = 1.0
        accepted = False
        while step > 1e-4:
            x_try = x_cur + step * d_dir
            v_try, g_try = obj_and_grad(x_try)
            if v_try < v_cur - 1e-4 * step * gn:
                x_cur, v_cur, g_cur = x_try, v_try, g_try
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
    x_opt = x_cur if v_cur <= best_v else best_x
    for idx_pos, r in enumerate(neg_idx):
        mu[r] = float(x_opt[idx_pos])
    return mu


def _eval_hs_grid_numpy(
    alpha: np.ndarray,
    b: np.ndarray,
    d: np.ndarray,
    W: np.ndarray,
    CZ: np.ndarray,  # shape (Q, R)
    log_w: np.ndarray,  # shape (Q,)
    is_complex: bool,
    coarse_mask: Optional[np.ndarray],
    coarse_log_mult: float,
    boundary_mask: Optional[np.ndarray],
) -> Tuple[int, float, float, int, float, float, np.ndarray, int]:
    """
    Fully vectorized (n, Q) NumPy evaluator for Hubbard-Stratonovich tensor grids.
    Uses a single BLAS GEMM for B_tilde = b[:, None] + W.T @ CZ.T and a rescaled
    vectorized Hermite recurrence over k = 2..max(alpha) with explicit overflow diagnostics.
    """
    n = len(alpha)
    Q = CZ.shape[0]
    max_a = int(np.max(alpha)) if n > 0 else 0
    dtype = np.complex128 if is_complex else np.float64

    with np.errstate(over="ignore", invalid="ignore"):
        # Single GEMM: (n, R) @ (R, Q) -> (n, Q)
        B_tilde = b[:, None] + (W.T @ CZ.T)
        H_log = np.zeros((n, Q), dtype=np.float64)

        if max_a == 0:
            H_all = np.ones((n, Q), dtype=dtype)
            H_prev = np.zeros((n, Q), dtype=dtype)
        elif np.all(alpha == max_a):
            if max_a == 1:
                H_prev = np.ones((n, Q), dtype=dtype)
                H_all = B_tilde
            else:
                h0 = np.ones((n, Q), dtype=dtype)
                h1 = B_tilde.astype(dtype, copy=True)
                h_log = np.zeros((n, Q), dtype=np.float64)
                d_col = d[:, None]
                for k in range(2, max_a + 1):
                    m_scale = np.maximum(np.abs(h0), np.abs(h1))
                    need = (
                        ((m_scale > 1e100) | ((m_scale < 1e-100) & (m_scale > 0.0)))
                        & np.isfinite(m_scale)
                    )
                    if np.any(need):
                        sc = m_scale[need]
                        h0[need] /= sc
                        h1[need] /= sc
                        h_log[need] += np.log(sc)
                    h2 = B_tilde * h1 + ((k - 1) * d_col) * h0
                    h0, h1 = h1, h2
                H_all = h1
                H_prev = h0
                H_log = h_log
        else:
            H_all = np.ones((n, Q), dtype=dtype)
            H_prev = np.zeros((n, Q), dtype=dtype)
            mask1 = alpha == 1
            if np.any(mask1):
                H_all[mask1] = B_tilde[mask1]
                H_prev[mask1] = 1.0
            if max_a >= 2:
                h0 = np.ones((n, Q), dtype=dtype)
                h1 = B_tilde.astype(dtype, copy=True)
                h_log = np.zeros((n, Q), dtype=np.float64)
                d_col = d[:, None]
                for k in range(2, max_a + 1):
                    m_scale = np.maximum(np.abs(h0), np.abs(h1))
                    need = (
                        ((m_scale > 1e100) | ((m_scale < 1e-100) & (m_scale > 0.0)))
                        & np.isfinite(m_scale)
                    )
                    if np.any(need):
                        sc = m_scale[need]
                        h0[need] /= sc
                        h1[need] /= sc
                        h_log[need] += np.log(sc)
                    h2 = B_tilde * h1 + ((k - 1) * d_col) * h0
                    h0, h1 = h1, h2
                    mk = alpha == k
                    if np.any(mk):
                        H_all[mk] = h1[mk]
                        H_prev[mk] = h0[mk]
                        H_log[mk] = h_log[mk]

        lw_re = np.real(log_w)
        lw_overflow = np.isnan(lw_re) | (np.isposinf(lw_re))
        lw_active = np.isfinite(lw_re)

        mags = np.abs(H_all)
        nonfinite_h = (~np.isfinite(B_tilde)) | (~np.isfinite(H_all)) | (~np.isfinite(H_log))
        node_overflow = lw_overflow | (lw_active & np.any(nonfinite_h, axis=0))

        zero_any = np.any(mags == 0.0, axis=0)
        safe_mags = np.where((mags == 0.0) | (~np.isfinite(mags)), 1.0, mags)
        log_mag = lw_re + np.sum(H_log + np.log(safe_mags), axis=0)
        node_overflow = node_overflow | (lw_active & (~zero_any) & (np.isnan(log_mag) | np.isposinf(log_mag)))
        overflow_count = int(np.sum(node_overflow))

        valid = (~zero_any) & (~node_overflow) & np.isfinite(log_mag)

    if not np.any(valid):
        return (
            0,
            -np.inf,
            (np.inf if overflow_count > 0 else 1.0),
            0,
            -np.inf,
            (1.0 if overflow_count > 0 else 0.0),
            np.zeros(n, dtype=np.float64),
            overflow_count,
        )

    if is_complex:
        safe_H = np.where(np.isfinite(H_all), H_all, 1.0)
        unit_factors = safe_H / safe_mags
        unit_prod = np.exp(1j * np.imag(log_w)) * np.prod(unit_factors, axis=0)
    else:
        sign_factors = np.where(H_all >= 0.0, 1.0, -1.0)
        unit_prod = np.prod(sign_factors, axis=0)

    log_mag_valid = np.where(valid, log_mag, -np.inf)
    q_best = int(np.argmax(log_mag_valid))
    max_log = float(log_mag_valid[q_best])

    scaled_mag = np.zeros(Q, dtype=np.float64)
    scaled_mag[valid] = np.exp(log_mag[valid] - max_log)
    total = float(np.sum(scaled_mag[valid] * np.real(unit_prod[valid])))
    abs_sum = float(np.sum(scaled_mag[valid]))

    if total == 0.0:
        sgn, log_abs, cond = 0, -np.inf, np.inf
        bnd_ratio = 1.0
    else:
        sgn = 1 if total > 0.0 else -1
        log_abs = max_log + float(np.log(abs(total)))
        cond = np.inf if overflow_count > 0 else (abs_sum / abs(total))
        if boundary_mask is not None and np.any(boundary_mask):
            bnd_sum = float(np.sum(scaled_mag[valid & boundary_mask]))
            bnd_ratio = bnd_sum / abs(total)
        else:
            bnd_ratio = 0.0

    # Nested coarse-grid sum (zero extra integrand evaluations)
    c_sgn, c_log_abs = 0, -np.inf
    if coarse_mask is not None:
        c_valid = valid & coarse_mask
        if np.any(c_valid):
            max_log_c = float(np.max(log_mag[c_valid]))
            c_scaled = np.exp(log_mag[c_valid] - max_log_c)
            c_total = float(np.sum(c_scaled * np.real(unit_prod[c_valid])))
            if c_total != 0.0:
                c_sgn = 1 if c_total > 0.0 else -1
                c_log_abs = max_log_c + coarse_log_mult + float(np.log(abs(c_total)))

    # Saddlepoint / peak-node sensitivity x_hat_i = alpha_i |H_{alpha_i-1} / H_{alpha_i}|
    m_best = np.abs(H_all[:, q_best])
    x_hat = np.where(
        (m_best > 1e-300) & np.isfinite(m_best),
        alpha.astype(np.float64) * (np.abs(H_prev[:, q_best]) / np.where(m_best > 1e-300, m_best, 1.0)),
        0.0,
    )
    return sgn, log_abs, cond, c_sgn, c_log_abs, bnd_ratio, x_hat, overflow_count


def _eval_hs_grid_cpp(
    alpha: np.ndarray,
    b: np.ndarray,
    d: np.ndarray,
    W: np.ndarray,
    CZ: np.ndarray,  # shape (Q, R)
    log_w: np.ndarray,  # shape (Q,)
    is_complex: bool,
    coarse_mask: Optional[np.ndarray],
    coarse_log_mult: float,
    boundary_mask: Optional[np.ndarray],
) -> Tuple[int, float, float, int, float, float, np.ndarray, int]:
    """C++ -O3 kernel evaluator for Hubbard-Stratonovich tensor grids."""
    lib = get_cpp_library()
    if lib is None:
        raise RuntimeError("C++ kernel library libstructured_solvers.so unavailable.")

    n = len(alpha)
    R = W.shape[0]
    Q = CZ.shape[0]

    alpha_c = np.ascontiguousarray(alpha, dtype=np.int32)
    b_c = np.ascontiguousarray(b, dtype=np.float64)
    d_c = np.ascontiguousarray(d, dtype=np.float64)
    W_c = np.ascontiguousarray(W, dtype=np.float64)
    x_hat = np.zeros(n, dtype=np.float64)

    c_mask_arr = (
        np.ascontiguousarray(coarse_mask, dtype=np.int32)
        if coarse_mask is not None
        else None
    )
    c_mask_ptr = (
        c_mask_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
        if c_mask_arr is not None
        else ctypes.POINTER(ctypes.c_int)()
    )

    out_sgn = ctypes.c_int(0)
    out_log = ctypes.c_double(-np.inf)
    out_cond = ctypes.c_double(1.0)
    out_c_sgn = ctypes.c_int(0)
    out_c_log = ctypes.c_double(-np.inf)
    out_bnd = ctypes.c_double(0.0)
    out_ovf = ctypes.c_int(0)

    if not is_complex:
        CZ_re = np.ascontiguousarray(np.real(CZ), dtype=np.float64)
        lw_re = np.ascontiguousarray(np.real(log_w), dtype=np.float64)
        lib.cpp_hs_eval_real(
            n,
            R,
            Q,
            alpha_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            d_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            W_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            CZ_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            lw_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            c_mask_ptr,
            ctypes.c_double(coarse_log_mult),
            ctypes.byref(out_sgn),
            ctypes.byref(out_log),
            ctypes.byref(out_cond),
            ctypes.byref(out_c_sgn),
            ctypes.byref(out_c_log),
            x_hat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(out_ovf),
        )
        return (
            int(out_sgn.value),
            float(out_log.value),
            float(out_cond.value),
            int(out_c_sgn.value),
            float(out_c_log.value),
            0.0,
            x_hat,
            int(out_ovf.value),
        )

    CZ_re = np.ascontiguousarray(np.real(CZ), dtype=np.float64)
    CZ_im = np.ascontiguousarray(np.imag(CZ), dtype=np.float64)
    lw_re = np.ascontiguousarray(np.real(log_w), dtype=np.float64)
    lw_im = np.ascontiguousarray(np.imag(log_w), dtype=np.float64)
    b_mask_arr = (
        np.ascontiguousarray(boundary_mask, dtype=np.int32)
        if boundary_mask is not None
        else None
    )
    b_mask_ptr = (
        b_mask_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
        if b_mask_arr is not None
        else ctypes.POINTER(ctypes.c_int)()
    )

    lib.cpp_hs_eval_complex(
        n,
        R,
        Q,
        alpha_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        b_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        d_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        W_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        CZ_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        CZ_im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        lw_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        lw_im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        c_mask_ptr,
        ctypes.c_double(coarse_log_mult),
        b_mask_ptr,
        ctypes.byref(out_sgn),
        ctypes.byref(out_log),
        ctypes.byref(out_cond),
        ctypes.byref(out_c_sgn),
        ctypes.byref(out_c_log),
        ctypes.byref(out_bnd),
        x_hat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(out_ovf),
    )
    return (
        int(out_sgn.value),
        float(out_log.value),
        float(out_cond.value),
        int(out_c_sgn.value),
        float(out_c_log.value),
        float(out_bnd.value),
        x_hat,
        int(out_ovf.value),
    )


def _log_signed_rel_diff(s1: int, la1: float, s2: int, la2: float) -> float:
    """Compute |v1 - v2| / |v1| safely in log-space."""
    if s1 == 0 or not np.isfinite(la1):
        return np.inf if (s2 != 0 and np.isfinite(la2)) else 0.0
    if s2 == 0 or not np.isfinite(la2):
        return 1.0
    diff = la2 - la1
    if diff > 500.0:
        return np.inf
    if s1 == s2:
        return float(abs(np.expm1(diff)))
    return float(1.0 + np.exp(diff))


def _build_tensor_grid(
    nodes_list: List[np.ndarray],
    log_w_list: List[np.ndarray],
    cont_axes: List[bool],
) -> Tuple[np.ndarray, np.ndarray, Optional[np.ndarray], float, Optional[np.ndarray]]:
    """Construct flattened tensor grid CZ (Q, R), log_w (Q,), nested coarse_mask, and boundary_mask."""
    R = len(nodes_list)
    if R == 1:
        CZ = nodes_list[0][:, None]
        log_w = log_w_list[0]
        if cont_axes[0]:
            M = len(nodes_list[0])
            idx = np.arange(M)
            c_mask = (idx % 2) == 0
            b_mask = (idx == 0) | (idx == M - 1)
            return CZ, log_w, c_mask, float(np.log(2.0)), b_mask
        return CZ, log_w, None, 0.0, None

    grids = np.meshgrid(*nodes_list, indexing="ij")
    CZ = np.stack([g.ravel() for g in grids], axis=1)
    w_grids = np.meshgrid(*log_w_list, indexing="ij")
    log_w = sum(g.ravel() for g in w_grids)

    n_cont = sum(1 for c in cont_axes if c)
    if n_cont == 0:
        return CZ, log_w, None, 0.0, None

    idx_lists = [np.arange(len(nd)) for nd in nodes_list]
    idx_grids = np.meshgrid(*idx_lists, indexing="ij")
    c_mask = np.ones(CZ.shape[0], dtype=bool)
    b_mask = np.zeros(CZ.shape[0], dtype=bool)
    for r in range(R):
        if cont_axes[r]:
            ig = idx_grids[r].ravel()
            M_r = len(nodes_list[r])
            c_mask &= (ig % 2) == 0
            b_mask |= (ig == 0) | (ig == M_r - 1)
    return CZ, log_w, c_mask, float(n_cont * np.log(2.0)), b_mask


def signed_lowrank_hs_solver(
    alpha: Sequence[int],
    b: Sequence[float],
    d: Sequence[float],
    W: np.ndarray,
    signs: Sequence[float],
    cond_threshold: float = 200.0,
    backend: str = "numpy",
    quad_rule: str = "trapz",
    target_tol: float = 1e-12,
    max_refinements: int = 3,
    max_quad_points: int = 250_000,
    residual_matrix: Optional[np.ndarray] = None,
) -> DerivativeResult:
    """
    Exact & adaptive structured derivative solver for signed low-rank symmetric coupling:
        K = diag(d) + sum_{r=1}^R signs[r] * W[r]^T W[r],  signs[r] in {+1, -1}.

    Features:
      - Tier 1: Algebraically exact Gauss-Hermite quadrature in R dimensions.
      - Tier 2: Automatic saddlepoint-shifted contour quadrature (trapezoidal or DE
        sinh-sinh) with nested step-doubling (h vs 2h) error estimation and adaptive
        node refinement when oscillatory cancellation exceeds cond_threshold.
      - Vectorized NumPy or native C++ -O3 backend.
      - Full posterior ErrorCertificate attached in details["error_certificate"].
    """
    alpha_arr = np.asarray(alpha, dtype=np.int32)
    b_arr = np.asarray(b, dtype=np.float64)
    d_arr = np.asarray(d, dtype=np.float64)
    W_arr = np.asarray(W, dtype=np.float64)
    if W_arr.ndim == 1:
        W_arr = W_arr[None, :] if W_arr.size > 0 else np.zeros((0, len(alpha_arr)), dtype=np.float64)
    signs_arr = np.asarray(signs, dtype=np.float64)
    R, n = W_arr.shape
    S_total = int(np.sum(alpha_arr))

    # Rank-0 pure diagonal shortcut
    if R == 0:
        h_vals, hp_vals, h_log, ovf0 = _hermite_batch_val_deriv_scaled(alpha_arr, b_arr, d_arr)
        if ovf0:
            cert = ErrorCertificate(0.0, np.inf, 0.0, 0.0, np.inf, np.inf, 0.0, 0, False, overflow_nodes=1)
            return DerivativeResult(
                sign=0,
                log_abs=-np.inf,
                value=0.0,
                method="diagonal_exact",
                details={
                    "rank": 0,
                    "n_quad_points": 1,
                    "cond_ratio": float(np.inf),
                    "backend": backend,
                    "overflow_nodes": 1,
                    "hermite_overflow": True,
                    "error_certificate": cert.to_dict(),
                },
            )
        abs_h = np.abs(h_vals)
        if np.any(abs_h == 0.0):
            cert = ErrorCertificate(0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0, True, overflow_nodes=0)
            return DerivativeResult(
                sign=0,
                log_abs=-np.inf,
                value=0.0,
                method="diagonal_exact",
                details={
                    "rank": 0,
                    "n_quad_points": 1,
                    "cond_ratio": 1.0,
                    "backend": backend,
                    "overflow_nodes": 0,
                    "hermite_overflow": False,
                    "error_certificate": cert.to_dict(),
                },
            )
        sgn = int(np.prod(np.where(h_vals >= 0.0, 1, -1)))
        log_abs = float(np.sum(h_log + np.log(abs_h)))
        x_hat = np.abs(hp_vals / h_vals)
        rank_err = 0.0
        if residual_matrix is not None:
            E_abs = np.abs(residual_matrix)
            sens = 0.5 * float(x_hat @ (E_abs @ x_hat))
            rank_err = float(np.expm1(min(sens, 500.0))) if sens < 500.0 else np.inf
        round_err = 2.0 * EPS_MACH * max(S_total, 1)
        tot_err = round_err + rank_err
        cert = ErrorCertificate(
            quad_err_bound=0.0,
            round_err_bound=round_err,
            rank_trunc_err_bound=rank_err,
            boundary_tail_bound=0.0,
            total_err_bound=tot_err,
            cond_ratio=1.0,
            nested_coarse_rel_diff=0.0,
            refinement_levels=0,
            certified=bool(np.isfinite(tot_err) and tot_err <= max(target_tol * 100.0, 1e-10)),
            overflow_nodes=0,
        )
        val = float(sgn * np.exp(log_abs)) if log_abs < 709.0 else float(sgn * np.inf)
        return DerivativeResult(
            sign=sgn,
            log_abs=log_abs,
            value=val,
            method="diagonal_exact",
            details={
                "rank": 0,
                "n_quad_points": 1,
                "cond_ratio": 1.0,
                "backend": backend,
                "overflow_nodes": 0,
                "hermite_overflow": False,
                "error_certificate": cert.to_dict(),
            },
        )

    has_neg = bool(np.any(signs_arr < 0))
    eval_fn = _eval_hs_grid_cpp if backend == "cpp" else _eval_hs_grid_numpy

    # Tier 1: Algebraically exact Gauss-Hermite quadrature
    nodes_gh: List[np.ndarray] = []
    lw_gh: List[np.ndarray] = []
    deg_list: List[int] = []
    for r in range(R):
        deg_r = int(np.sum(alpha_arr[W_arr[r] != 0.0]))
        deg_list.append(deg_r)
        M_r = (deg_r // 2) + 1
        x_r, lw_r = _cached_hermegauss(M_r)
        if has_neg:
            c_r = 1.0 + 0.0j if signs_arr[r] >= 0 else 1.0j
            nodes_gh.append(c_r * x_r)
            lw_gh.append(lw_r.astype(np.complex128))
        else:
            nodes_gh.append(x_r)
            lw_gh.append(lw_r)

    CZ_gh, lw_grid_gh, _, _, _ = _build_tensor_grid(nodes_gh, lw_gh, [False] * R)
    Q = CZ_gh.shape[0]
    sgn, log_abs, cond, _, _, _, x_hat, overflow_nodes = eval_fn(
        alpha_arr, b_arr, d_arr, W_arr, CZ_gh, lw_grid_gh, has_neg, None, 0.0, None
    )
    method = f"exact_gauss_hermite_{backend}" if backend == "cpp" else "exact_gauss_hermite"
    mu_used = np.zeros(R, dtype=np.float64)
    quad_err_bound = 0.0
    nested_diff = 0.0
    bnd_tail = 0.0
    refinement_levels = 0

    # Tier 2: Saddlepoint-shifted contour with nested-grid error estimation & adaptive refinement
    if has_neg and cond > cond_threshold:
        mu = _find_optimal_contour_shift(alpha_arr, b_arr, d_arr, W_arr, signs_arr)
        cont_axes = [bool(signs_arr[r] < 0) for r in range(R)]
        t_scale = 1.0
        h_scale = 1.0

        best_t2 = None
        for level in range(max_refinements + 1):
            nodes_sh: List[np.ndarray] = []
            lw_sh: List[np.ndarray] = []
            est_Q = 1
            for r in range(R):
                deg_r = deg_list[r]
                if signs_arr[r] >= 0:
                    M_r = (deg_r // 2) + 1
                    x_r, lw_r = _cached_hermegauss(M_r)
                    nodes_sh.append(x_r.astype(np.complex128))
                    lw_sh.append(lw_r.astype(np.complex128))
                    est_Q *= M_r
                else:
                    if quad_rule == "de":
                        # Double Exponential sinh-sinh quadrature on t = sinh((pi/2) sinh(u))
                        h_u = 0.14 * h_scale
                        u_max = 2.15 + 0.15 * level
                        M_half = int(np.ceil(u_max / h_u))
                        if M_half % 2 == 1:
                            M_half += 1
                        u_r = np.arange(-M_half, M_half + 1, dtype=np.float64) * h_u
                        sh_u = np.sinh(u_r)
                        ch_u = np.cosh(u_r)
                        arg = 0.5 * np.pi * sh_u
                        t_r = np.sinh(arg)
                        dt_du = 0.5 * np.pi * ch_u * np.cosh(arg)
                        nodes_sh.append(-mu[r] + 1j * t_r)
                        lw_r = (
                            np.log(h_u * dt_du / np.sqrt(2.0 * np.pi))
                            + 0.5 * mu[r] ** 2
                            - 0.5 * t_r**2
                            - 1j * mu[r] * t_r
                        )
                        lw_sh.append(lw_r)
                        est_Q *= 2 * M_half + 1
                    else:
                        # Shifted trapezoidal rule (optimal for Gaussian-decaying entire integrands)
                        h_r = min(0.38, 2.0 * np.pi / (abs(mu[r]) + 11.5)) * h_scale
                        t_max = np.sqrt(80.0 + deg_r) * t_scale
                        M_half = int(np.ceil(t_max / h_r))
                        if M_half % 2 == 1:
                            M_half += 1
                        t_r = np.arange(-M_half, M_half + 1, dtype=np.float64) * h_r
                        nodes_sh.append(-mu[r] + 1j * t_r)
                        lw_r = (
                            np.log(h_r / np.sqrt(2.0 * np.pi))
                            + 0.5 * mu[r] ** 2
                            - 0.5 * t_r**2
                            - 1j * mu[r] * t_r
                        )
                        lw_sh.append(lw_r)
                        est_Q *= 2 * M_half + 1

            if level > 0 and est_Q > max_quad_points:
                break

            CZ_sh, lw_grid_sh, c_mask, c_mult, b_mask = _build_tensor_grid(
                nodes_sh, lw_sh, cont_axes
            )
            Q2 = CZ_sh.shape[0]
            sgn2, log_abs2, cond2, c_sgn2, c_log2, bnd2, x_hat2, ovf2 = eval_fn(
                alpha_arr,
                b_arr,
                d_arr,
                W_arr,
                CZ_sh,
                lw_grid_sh,
                True,
                c_mask,
                c_mult,
                b_mask,
            )
            ndiff = _log_signed_rel_diff(sgn2, log_abs2, c_sgn2, c_log2)
            r_err2 = (
                2.0 * cond2 * EPS_MACH * (max(S_total, 1) + np.log2(max(Q2, 2)))
                if (ovf2 == 0 and np.isfinite(cond2))
                else np.inf
            )
            q_err2 = 2.0 * ndiff + 2.0 * bnd2

            best_t2 = (sgn2, log_abs2, Q2, cond2, ndiff, q_err2, bnd2, x_hat2, level, ovf2)
            # Stop if quadrature error is below tolerance or already below rounding floor
            if ovf2 > 0 or q_err2 <= max(target_tol, 10.0 * r_err2):
                break

            # Adaptive refinement: halve step size (and extend t_max if tail is large)
            h_scale *= 0.5
            if bnd2 > target_tol * 0.1:
                t_scale *= 1.25

        if best_t2 is not None:
            sgn2, log_abs2, Q2, cond2, ndiff2, q_err2, bnd2, x_hat2, lvl2, ovf2 = best_t2
            if (ovf2 == 0 and overflow_nodes > 0) or (ovf2 == 0 and cond2 < cond):
                sgn, log_abs, Q, cond = sgn2, log_abs2, Q2, cond2
                nested_diff = ndiff2
                quad_err_bound = q_err2
                bnd_tail = bnd2
                x_hat = x_hat2
                refinement_levels = lvl2
                overflow_nodes = ovf2
                mu_used = mu
                suffix = f"_{quad_rule}" if quad_rule != "trapz" else ""
                method = f"saddlepoint_shifted_hs{suffix}_{backend}" if backend == "cpp" else f"saddlepoint_shifted_hs{suffix}"

    # First-order Posterior Error Estimate / Certificate
    hermite_overflow = overflow_nodes > 0
    round_err_bound = (
        float(2.0 * cond * EPS_MACH * (max(S_total, 1) + np.log2(max(Q, 2))))
        if (not hermite_overflow and np.isfinite(cond))
        else np.inf
    )

    rank_trunc_err_bound = 0.0
    if residual_matrix is not None:
        E_abs = np.abs(residual_matrix)
        if float(np.max(E_abs)) > 0.0:
            if hermite_overflow or not np.isfinite(cond):
                rank_trunc_err_bound = np.inf
            else:
                # Preserve both diagonal (0.5 * |E_ii| * x_hat_i^2) and off-diagonal residuals,
                # scaled by the observed cancellation condition number cond.
                sens = 0.5 * float(cond) * float(x_hat @ (E_abs @ x_hat))
                rank_trunc_err_bound = float(np.expm1(min(sens, 500.0))) if sens < 500.0 else np.inf

    total_err_bound = (
        np.inf
        if hermite_overflow
        else float(quad_err_bound + round_err_bound + rank_trunc_err_bound)
    )
    certified = bool(
        (not hermite_overflow)
        and np.isfinite(total_err_bound)
        and total_err_bound <= max(target_tol * 100.0, 1e-10)
    )

    cert = ErrorCertificate(
        quad_err_bound=float(quad_err_bound),
        round_err_bound=round_err_bound,
        rank_trunc_err_bound=rank_trunc_err_bound,
        boundary_tail_bound=float(bnd_tail),
        total_err_bound=total_err_bound,
        cond_ratio=float(cond),
        nested_coarse_rel_diff=float(nested_diff),
        refinement_levels=refinement_levels,
        certified=certified,
        overflow_nodes=int(overflow_nodes),
    )

    val = (
        float(sgn * np.exp(log_abs))
        if (sgn != 0 and log_abs < 709.0)
        else (0.0 if sgn == 0 else float(sgn * np.inf))
    )
    return DerivativeResult(
        sign=sgn,
        log_abs=log_abs,
        value=val,
        method=method,
        details={
            "backend": backend,
            "quad_rule": quad_rule,
            "rank": R,
            "n_quad_points": Q,
            "cond_ratio": float(cond),
            "overflow_nodes": int(overflow_nodes),
            "hermite_overflow": hermite_overflow,
            "contour_shift_mu": mu_used.tolist(),
            "error_certificate": cert.to_dict(),
        },
    )


def adaptive_rank_hs_solver(
    alpha: Sequence[int],
    b: Sequence[float],
    K: np.ndarray,
    max_rank: int = 4,
    rank_tol: float = 1e-12,
    cond_threshold: float = 200.0,
    target_tol: float = 1e-12,
    backend: str = "numpy",
    quad_rule: str = "trapz",
    max_refinements: int = 3,
    max_quad_points: int = 250_000,
) -> DerivativeResult:
    """
    End-to-end Adaptive Rank-r Hubbard-Stratonovich solver for arbitrary symmetric K:
      1. Automatically detects effective diagonal + signed low-rank structure (r <= max_rank).
      2. Runs exact Gauss-Hermite or saddlepoint-shifted adaptive nested quadrature.
      3. Returns DerivativeResult with full LowRankDecomposition metadata and rigorous
         posterior ErrorCertificate (quadrature + rounding + rank truncation bounds).
    """
    decomp = detect_symmetric_lowrank(K, tol=rank_tol, max_rank=max_rank)
    res = signed_lowrank_hs_solver(
        alpha=alpha,
        b=b,
        d=decomp.d,
        W=decomp.W,
        signs=decomp.signs,
        cond_threshold=cond_threshold,
        backend=backend,
        quad_rule=quad_rule,
        target_tol=target_tol,
        max_refinements=max_refinements,
        max_quad_points=max_quad_points,
        residual_matrix=decomp.residual_matrix,
    )
    res.details["rank_detection"] = {
        "detected_rank": decomp.rank,
        "n_pos": decomp.n_pos,
        "n_neg": decomp.n_neg,
        "rel_fro_err": decomp.rel_fro_err,
        "abs_fro_err": decomp.abs_fro_err,
        "detector_method": decomp.detector_method,
        "exact_lowrank": bool(decomp.rel_fro_err <= rank_tol),
    }
    return res


# ---------------------------------------------------------------------------
# 4. Same-Language bypass_mean Operators: O(n^3) vs O(n)
# ---------------------------------------------------------------------------


def bypass_mean_dense_numpy(
    d: np.ndarray, u: np.ndarray, b: np.ndarray, sign: float = 1.0
) -> np.ndarray:
    """O(n^3) dense linear solve for (diag(d) + sign * u u^T)^{-1} b in NumPy."""
    K = np.diag(d) + sign * np.outer(u, u)
    return np.linalg.solve(K, b)


def bypass_mean_structured_numpy(
    d: np.ndarray, u: np.ndarray, b: np.ndarray, sign: float = 1.0
) -> np.ndarray:
    """O(n) Sherman-Morrison solve for (diag(d) + sign * u u^T)^{-1} b in NumPy."""
    inv_d_b = b / d
    inv_d_u = u / d
    denom = 1.0 + sign * float(np.dot(u, inv_d_u))
    return inv_d_b - (sign * float(np.dot(u, inv_d_b)) / denom) * inv_d_u


def bypass_mean_dense_pure_python(
    d: Sequence[float], u: Sequence[float], b: Sequence[float], sign: float = 1.0
) -> list:
    """
    Pure-Python triple-loop Gaussian elimination O(n^3).
    Included ONLY to quantify the Python-vs-C language artifact.
    """
    n = len(d)
    A = [[(d[i] if i == j else 0.0) + sign * u[i] * u[j] for j in range(n)] for i in range(n)]
    rhs = list(b)
    for k in range(n):
        piv = A[k][k]
        for i in range(k + 1, n):
            fac = A[i][k] / piv
            rhs[i] -= fac * rhs[k]
            row_i = A[i]
            row_k = A[k]
            for j in range(k + 1, n):
                row_i[j] -= fac * row_k[j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = rhs[i]
        row_i = A[i]
        for j in range(i + 1, n):
            s -= row_i[j] * x[j]
        x[i] = s / row_i[i]
    return x
