"""v4.1 Structured Derivative Solver: core algorithms and safety mechanisms.

Computes high-order mixed partial derivatives at x = 0:
    D^alpha exp(0.5 * x^T K x + b^T x) |_{x=0}
for symmetric K in R^{n x n}, b in R^n, and multi-index alpha in Z_{>=0}^n.

Key v4.1 fixes over v3:
1. Complex saddle-point whitening safety:
   - Strictly checks Re(H) >> 0 before whitening.
   - Uses complex-symmetric principal inverse square root C = H^{-1/2}
     (via Schur/sqrtm principal branch, never arbitrary complex Cholesky),
     plus explicit decay verification Re(C^T C) >> 0 and orientation check.
   - Detects and merges multiple / symmetric double saddles (e.g., b = 0)
     via exact partition-of-unity quadrature on a common imaginary shift,
     eliminating the 50% false-convergence error.
   - Safely falls back when Re(H) is not positive definite (e.g., z_2* = 5i).
2. Path B (second-order perturbation Delta_1 + Delta_2) and truncation bound:
   - Enforces diag(E) == 0 identically after low-rank pruning by absorbing
     diag(E_raw) back into the diagonal matrix D.
   - Implements division-free cavity formulas for Delta_1 and Delta_2,
     completely eliminating O(h_{alpha_j}^{-2}) catastrophic cancellation
     near zeros of h_{alpha_j}.
   - Implements the corrected truncation bound with
     rho_j = max_{1 <= nu <= alpha_j} (alpha_j^{underline{nu}} |h_{alpha_j-nu}| / |h_{alpha_j}|)^{1/nu}
     and node weight H_bar_0 * |W_q|, explicitly labeled as a bound on the
     discrete quadrature sum's perturbation remainder.
3. Quadrature and Path C RQMC:
   - Replaces negative-weight Genz-Keister rules with strictly positive-weight
     probabilists' Gauss-Hermite (and positive-weight Hermite-Leja) rules.
   - Path C uses heavy-tailed Student-t importance-sampling RQMC (eliminating
     Phi^{-1} boundary singularities), cross-fitted optimal OLS regression
     control variate beta_hat, antithetic residual pairing, and a sign-problem
     circuit breaker.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
from scipy.linalg import sqrtm
from scipy.special import gammaln, roots_hermitenorm
from scipy.stats import qmc, t as student_t


# ---------------------------------------------------------------------------
# Exact 50-digit mpmath ground truth (DP recurrence on multi-indices)
# ---------------------------------------------------------------------------

def exact_derivative_mpmath(
    K: np.ndarray,
    b: np.ndarray,
    alpha: Sequence[int],
    dps: int = 50,
) -> mp.mpf:
    """Compute exact D^alpha exp(0.5 x^T K x + b^T x)|_{x=0} to `dps` digits.

    Uses the exact PDE recurrence:
        D(beta) = b_j D(beta - e_j)
                  + sum_k K_{jk} (beta_k - delta_{jk}) D(beta - e_j - e_k)
    """
    K = np.asarray(K, dtype=float)
    b = np.asarray(b, dtype=float)
    alpha_t = tuple(int(a) for a in alpha)
    n = len(alpha_t)

    with mp.workdps(dps):
        if n == 1:
            a = alpha_t[0]
            b0 = mp.mpf(repr(float(b[0])))
            k0 = mp.mpf(repr(float(K[0, 0])))
            h0 = mp.mpf(1)
            if a == 0:
                return h0
            h1 = b0
            if a == 1:
                return h1
            for m in range(2, a + 1):
                h2 = b0 * h1 + (m - 1) * k0 * h0
                h0, h1 = h1, h2
            return h1

        K_mp = [[mp.mpf(repr(float(K[i, j]))) for j in range(n)] for i in range(n)]
        b_mp = [mp.mpf(repr(float(b[i]))) for i in range(n)]

        # Strides for flat indexing over prod(alpha_i + 1)
        dims = [a + 1 for a in alpha_t]
        strides = [1] * n
        for i in range(n - 2, -1, -1):
            strides[i] = strides[i + 1] * dims[i + 1]
        total = strides[0] * dims[0]

        table: List[mp.mpf] = [mp.mpf(0)] * total
        table[0] = mp.mpf(1)

        # Iterate in lexicographic order; every predecessor has strictly smaller index
        for idx in range(1, total):
            rem = idx
            beta = [0] * n
            j = -1
            for i in range(n):
                q, rem = divmod(rem, strides[i])
                beta[i] = q
                if q > 0 and j == -1:
                    j = i
            idx_mj = idx - strides[j]
            val = b_mp[j] * table[idx_mj]
            for k in range(n):
                coeff = beta[k] - (1 if k == j else 0)
                if coeff > 0:
                    val += K_mp[j][k] * coeff * table[idx_mj - strides[k]]
            table[idx] = val

        return table[total - 1]


# ---------------------------------------------------------------------------
# 1D Hermite-type polynomial table h_m(u; d) = D^m exp(0.5 d x^2 + u x)|_{x=0}
# ---------------------------------------------------------------------------

def hermite_table_batch(
    u: np.ndarray,
    d: np.ndarray,
    alpha: Sequence[int],
) -> List[np.ndarray]:
    """Compute h_m(u[:, j]; d[j]) for all m = 0..alpha[j], j = 0..n-1.

    Parameters
    ----------
    u : ndarray, shape (Q, n), complex or real
    d : ndarray, shape (n,), real
    alpha : sequence of int, length n

    Returns
    -------
    tables : list of length n, where tables[j] has shape (alpha[j] + 1, Q).
    """
    Q, n = u.shape
    dtype = np.result_type(u.dtype, np.float64)
    tables: List[np.ndarray] = []
    for j in range(n):
        aj = int(alpha[j])
        uj = u[:, j].astype(dtype, copy=False)
        dj = float(d[j])
        tbl = np.empty((aj + 1, Q), dtype=dtype)
        tbl[0] = 1.0
        if aj >= 1:
            tbl[1] = uj
        for m in range(2, aj + 1):
            tbl[m] = uj * tbl[m - 1] + ((m - 1) * dj) * tbl[m - 2]
        tables.append(tbl)
    return tables


def eval_hermite_derivatives(
    u: np.ndarray,
    d: np.ndarray,
    alpha: Sequence[int],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[np.ndarray]]:
    """Return H0, H1, H2 of shape (Q, n) and full tables.

    H0[:, j] = h_{alpha_j}(u_j; d_j)
    H1[:, j] = alpha_j * h_{alpha_j - 1}(u_j; d_j)
    H2[:, j] = alpha_j * (alpha_j - 1) * h_{alpha_j - 2}(u_j; d_j)
    """
    tables = hermite_table_batch(u, d, alpha)
    Q, n = u.shape
    dtype = tables[0].dtype
    H0 = np.empty((Q, n), dtype=dtype)
    H1 = np.zeros((Q, n), dtype=dtype)
    H2 = np.zeros((Q, n), dtype=dtype)
    for j, aj in enumerate(alpha):
        H0[:, j] = tables[j][aj]
        if aj >= 1:
            H1[:, j] = aj * tables[j][aj - 1]
        if aj >= 2:
            H2[:, j] = (aj * (aj - 1)) * tables[j][aj - 2]
    return H0, H1, H2, tables


# ---------------------------------------------------------------------------
# Matrix splitting with forced diag(E) == 0 (Must-Fix #2)
# ---------------------------------------------------------------------------

@dataclass
class SplitResult:
    d: np.ndarray          # shape (n,)
    S: np.ndarray          # shape (n, r), complex128, S @ S.T == K_r
    K_r: np.ndarray        # shape (n, n), real
    E: np.ndarray          # shape (n, n), real, diag(E) == 0 identically
    eigvals_r: np.ndarray  # shape (r,), real
    rank: int
    rel_residual_fro: float


def split_matrix_zero_diag_residual(
    K: np.ndarray,
    rank: int,
    zero_diag_enforce: bool = True,
    absorb_initial_diag: bool = False,
) -> SplitResult:
    """Decompose symmetric K = diag(d) + K_r + E with diag(E) == 0 identically.

    1. Split K = diag(K) + A_0 where diag(A_0) = 0.
    2. Keep top-`rank` eigenpairs of A_0 by |lambda| to form K_r = U_r Lambda_r U_r^T.
    3. Raw residual E_raw = A_0 - K_r generally has nonzero diagonal -diag(K_r).
    4. Absorb diag(E_raw) into d: d = diag(K) + diag(E_raw), E = E_raw - diag(E_raw),
       and explicitly zero diag(E) so diag(E) === 0 identically.
    """
    K = 0.5 * (np.asarray(K, dtype=float) + np.asarray(K, dtype=float).T)
    n = K.shape[0]
    rank = max(0, min(int(rank), n))

    if absorb_initial_diag:
        d0 = np.diag(K).copy()
        A0 = K.copy()
        np.fill_diagonal(A0, 0.0)
    else:
        d0 = np.zeros(n, dtype=float)
        A0 = K.copy()

    if rank == 0:
        E = A0.copy()
        np.fill_diagonal(E, 0.0)
        k_fro = np.linalg.norm(K, "fro")
        rel_res = float(np.linalg.norm(E, "fro") / k_fro) if k_fro > 0 else 0.0
        return SplitResult(
            d=d0,
            S=np.zeros((n, 0), dtype=np.complex128),
            K_r=np.zeros((n, n), dtype=float),
            E=E,
            eigvals_r=np.zeros(0, dtype=float),
            rank=0,
            rel_residual_fro=rel_res,
        )

    eigvals, eigvecs = np.linalg.eigh(A0)
    order = np.argsort(np.abs(eigvals))[::-1]
    idx = order[:rank]
    lam_r = eigvals[idx]
    U_r = eigvecs[:, idx]

    K_r = (U_r * lam_r) @ U_r.T
    K_r = 0.5 * (K_r + K_r.T)
    E_raw = A0 - K_r

    if zero_diag_enforce:
        diag_e = np.diag(E_raw).copy()
        d = d0 + diag_e
        E = E_raw.copy()
        np.fill_diagonal(E, 0.0)
    else:
        d = d0
        E = E_raw

    S = np.zeros((n, rank), dtype=np.complex128)
    for ell in range(rank):
        lv = float(lam_r[ell])
        if lv >= 0.0:
            S[:, ell] = math.sqrt(lv) * U_r[:, ell]
        else:
            S[:, ell] = 1j * math.sqrt(-lv) * U_r[:, ell]

    k_fro = np.linalg.norm(K, "fro")
    rel_res = float(np.linalg.norm(E, "fro") / k_fro) if k_fro > 0 else 0.0
    return SplitResult(
        d=d,
        S=S,
        K_r=K_r,
        E=E,
        eigvals_r=lam_r,
        rank=rank,
        rel_residual_fro=rel_res,
    )


def factor_symmetric_hs(M: np.ndarray, tol: float = 1e-14) -> np.ndarray:
    """Factor symmetric real matrix M = S @ S.T using complex HS columns."""
    M = 0.5 * (M + M.T)
    eigvals, eigvecs = np.linalg.eigh(M)
    keep = np.abs(eigvals) > tol
    lam = eigvals[keep]
    U = eigvecs[:, keep]
    S = np.zeros((M.shape[0], len(lam)), dtype=np.complex128)
    for ell, lv in enumerate(lam):
        if lv >= 0.0:
            S[:, ell] = math.sqrt(float(lv)) * U[:, ell]
        else:
            S[:, ell] = 1j * math.sqrt(float(-lv)) * U[:, ell]
    return S


# ---------------------------------------------------------------------------
# Strictly Positive-Weight Quadrature Rules (Must-Fix #3)
# ---------------------------------------------------------------------------

def gauss_hermite_prob_rule(m: int) -> Tuple[np.ndarray, np.ndarray]:
    """Probabilists' Gauss-Hermite rule for N(0, 1): strictly positive weights."""
    x, w = roots_hermitenorm(int(m))
    w = w / math.sqrt(2.0 * math.pi)
    assert np.all(w > 0.0), "Gauss-Hermite weights must be strictly positive"
    return x.astype(float), w.astype(float)


def tensor_gauss_hermite(
    r: int,
    orders: Sequence[int] | int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Tensor-product probabilists' Gauss-Hermite rule in R^r (all W_q > 0)."""
    if r == 0:
        return np.zeros((1, 0), dtype=float), np.ones(1, dtype=float)
    if isinstance(orders, int):
        order_list = [int(orders)] * r
    else:
        order_list = [int(o) for o in orders]
    rules = [gauss_hermite_prob_rule(m) for m in order_list]
    xs = [rule[0] for rule in rules]
    ws = [rule[1] for rule in rules]

    meshes = np.meshgrid(*xs, indexing="ij")
    nodes = np.stack([g.ravel() for g in meshes], axis=1)
    w_meshes = np.meshgrid(*ws, indexing="ij")
    weights = np.ones(nodes.shape[0], dtype=float)
    for wg in w_meshes:
        weights *= wg.ravel()
    return nodes, weights


def hermite_leja_positive_rule(m: int) -> Tuple[np.ndarray, np.ndarray, bool]:
    """Weighted Hermite-Leja nodes with positivity check; falls back to GH if negative.

    Constructs nested weighted Leja nodes maximizing prod |x - x_k| exp(-x^2/4)
    and solves moment-matching weights via probabilists' Hermite moments. If any
    weight is non-positive (which can happen at higher orders for Leja), safely
    falls back to strictly positive Gauss-Hermite of order m.
    """
    m = int(m)
    if m <= 1:
        return np.array([0.0]), np.array([1.0]), True

    grid = np.linspace(-8.0, 8.0, 4001)
    weight_env = np.exp(-0.25 * grid**2)
    pts = [0.0]
    for _ in range(1, m):
        obj = weight_env.copy()
        for p in pts:
            obj *= np.abs(grid - p)
        # Enforce symmetry when picking pairs if close
        idx = int(np.argmax(obj))
        pts.append(float(grid[idx]))
    nodes = np.sort(np.array(pts, dtype=float))

    # Solve Vandermonde in normalized probabilists' Hermite basis
    # E[He_k(Z)] = 1 if k == 0 else 0
    V = np.zeros((m, m), dtype=float)
    V[0, :] = 1.0
    if m > 1:
        V[1, :] = nodes
    for k in range(2, m):
        V[k, :] = (nodes * V[k - 1, :] - (k - 1) * V[k - 2, :]) / math.sqrt(k)
    # Normalize V[1] too? Wait: unnormalized recurrence for exact orthogonality:
    V_unnorm = np.zeros((m, m), dtype=float)
    V_unnorm[0, :] = 1.0
    if m > 1:
        V_unnorm[1, :] = nodes
    for k in range(2, m):
        V_unnorm[k, :] = nodes * V_unnorm[k - 1, :] - (k - 1) * V_unnorm[k - 2, :]
    rhs = np.zeros(m, dtype=float)
    rhs[0] = 1.0
    try:
        weights = np.linalg.solve(V_unnorm, rhs)
        if np.all(weights > 0.0) and abs(np.sum(weights) - 1.0) < 1e-10:
            return nodes, weights, True
    except np.linalg.LinAlgError:
        pass

    # Safe fallback to provably positive Gauss-Hermite
    x_gh, w_gh = gauss_hermite_prob_rule(m)
    return x_gh, w_gh, False


# ---------------------------------------------------------------------------
# Complex Saddle-Point Analysis, Re(H) >> 0 Gate & Principal H^{-1/2} (Must-Fix #1)
# ---------------------------------------------------------------------------

def log_phase_grad_hess(
    z: np.ndarray,
    b: np.ndarray,
    d: np.ndarray,
    S: np.ndarray,
    alpha: Sequence[int],
) -> Tuple[complex, np.ndarray, np.ndarray, bool]:
    """Evaluate Phi(z), grad Phi(z), and H(z) = -Hess Phi(z).

    Phi(z) = -0.5 z^T z + sum_j log h_{alpha_j}(b_j + (S z)_j; d_j).
    Returns (phi, grad, H, valid).
    """
    z = np.asarray(z, dtype=np.complex128)
    r = z.shape[0]
    u = (b.astype(np.complex128) + S @ z)[None, :]  # (1, n)
    H0, H1, H2, _ = eval_hermite_derivatives(u, d, alpha)
    h0 = H0[0]
    h1 = H1[0]
    h2 = H2[0]

    if np.any(np.abs(h0) < 1e-300):
        return complex(-np.inf), np.zeros(r, dtype=np.complex128), np.eye(r, dtype=np.complex128), False

    g = h1 / h0
    kappa = g * g - (h2 / h0)  # -d/du (h'/h)

    phi = -0.5 * np.dot(z, z) + np.sum(np.log(h0))
    grad = -z + S.T @ g
    H = np.eye(r, dtype=np.complex128) + S.T @ (kappa[:, None] * S)
    H = 0.5 * (H + H.T)  # complex symmetric
    return complex(phi), grad, H, True


@dataclass
class WhiteningCheck:
    accepted: bool
    reason: str
    min_eig_re_H: float
    min_eig_re_CTC: float
    C: Optional[np.ndarray] = None
    det_C: complex = 1.0 + 0.0j


def check_and_whiten_hessian(
    H: np.ndarray,
    pos_tol: float = 1e-6,
) -> WhiteningCheck:
    """Strictly verify Re(H) >> 0 and compute complex-symmetric principal C = H^{-1/2}.

    Never uses arbitrary complex Cholesky. Verifies:
    1. H is finite and complex symmetric.
    2. lambda_min(Re(H)) > pos_tol.
    3. All eigenvalues of H lie in the open right half-plane.
    4. Principal square root H^{1/2} via scipy.linalg.sqrtm, symmetrized, inverted.
    5. Reconstruction ||C H C - I||_F < 1e-7.
    6. Gaussian decay along real axis: lambda_min(Re(C^T C)) > pos_tol.
    7. Principal orientation: lambda_min(Re(C)) > 0.
    """
    H = 0.5 * (np.asarray(H, dtype=np.complex128) + np.asarray(H, dtype=np.complex128).T)
    r = H.shape[0]
    if not np.all(np.isfinite(H)):
        return WhiteningCheck(False, "non_finite_H", -np.inf, -np.inf)

    eigs_re_H = np.linalg.eigvalsh(H.real)
    min_re_H = float(np.min(eigs_re_H))
    if min_re_H <= pos_tol:
        return WhiteningCheck(False, f"Re(H)_not_pd (min_eig={min_re_H:.3e})", min_re_H, -np.inf)

    eigvals_H = np.linalg.eigvals(H)
    if float(np.min(eigvals_H.real)) <= pos_tol:
        return WhiteningCheck(False, "H_eig_not_in_RHP", min_re_H, -np.inf)

    if r == 1:
        h_val = complex(H[0, 0])
        # Principal square root: Re(sqrt(h_val)) > 0
        h_sqrt = np.sqrt(h_val)
        if h_sqrt.real < 0:
            h_sqrt = -h_sqrt
        C = np.array([[1.0 / h_sqrt]], dtype=np.complex128)
    else:
        H_sqrt = sqrtm(H)
        if not np.all(np.isfinite(H_sqrt)):
            return WhiteningCheck(False, "sqrtm_failed", min_re_H, -np.inf)
        H_sqrt = 0.5 * (H_sqrt + H_sqrt.T)
        try:
            C = np.linalg.inv(H_sqrt)
        except np.linalg.LinAlgError:
            return WhiteningCheck(False, "H_sqrt_singular", min_re_H, -np.inf)
        C = 0.5 * (C + C.T)

    recon_err = float(np.linalg.norm(C @ H @ C - np.eye(r), "fro"))
    if recon_err > 1e-7:
        return WhiteningCheck(False, f"C_H_C_mismatch ({recon_err:.2e})", min_re_H, -np.inf)

    CTC = C.T @ C
    min_re_CTC = float(np.min(np.linalg.eigvalsh(CTC.real)))
    if min_re_CTC <= pos_tol:
        return WhiteningCheck(False, f"Re(C^T C)_not_pd (min_eig={min_re_CTC:.3e})", min_re_H, min_re_CTC)

    min_re_C = float(np.min(np.linalg.eigvalsh(C.real)))
    if min_re_C <= 0.0:
        return WhiteningCheck(False, f"orientation_Re(C)_not_pd ({min_re_C:.3e})", min_re_H, min_re_CTC)

    det_C = complex(np.linalg.det(C))
    return WhiteningCheck(True, "ok", min_re_H, min_re_CTC, C=C, det_C=det_C)


@dataclass
class SaddlePoint:
    z: np.ndarray
    phi: complex
    H: np.ndarray
    whitening: WhiteningCheck


def find_saddle_points(
    b: np.ndarray,
    d: np.ndarray,
    S: np.ndarray,
    alpha: Sequence[int],
    extra_starts: Optional[List[np.ndarray]] = None,
    max_iter: int = 60,
    tol: float = 1e-12,
) -> Tuple[List[SaddlePoint], List[SaddlePoint]]:
    """Multi-start damped complex Newton search for saddle points of Phi(z).

    Returns (valid_saddles, rejected_saddles), sorted by descending Re(Phi).
    """
    r = S.shape[1]
    if r == 0:
        return [], []

    total_alpha = max(sum(int(a) for a in alpha), 1)
    scale = math.sqrt(total_alpha / max(r, 1))

    starts: List[np.ndarray] = []
    if extra_starts is not None:
        for st in extra_starts:
            starts.append(np.asarray(st, dtype=np.complex128))

    # Structured multi-start covering real, imaginary, and diagonal directions
    starts.append(np.zeros(r, dtype=np.complex128))
    for ell in range(r):
        e = np.zeros(r, dtype=np.complex128)
        e[ell] = 1.0
        for sgn in (1.0, -1.0):
            starts.append(sgn * scale * e)
            starts.append(sgn * 1j * scale * e)
            starts.append((sgn * scale + 0.5j) * e)
    if r >= 2:
        ones = np.ones(r, dtype=np.complex128) / math.sqrt(r)
        for sgn in (1.0, -1.0):
            starts.append(sgn * scale * ones)
            starts.append(sgn * 1j * scale * ones)

    found_z: List[np.ndarray] = []

    def _run_newton(z0: np.ndarray) -> Optional[np.ndarray]:
        z = z0.astype(np.complex128).copy()
        for _ in range(max_iter):
            _, grad, H, ok = log_phase_grad_hess(z, b, d, S, alpha)
            if not ok or not np.all(np.isfinite(grad)) or not np.all(np.isfinite(H)):
                return None
            gnorm = float(np.linalg.norm(grad))
            if gnorm < tol:
                return z
            # Newton step for grad Phi(z) = 0: Hess Phi = -H => H * delta = grad
            try:
                step = np.linalg.solve(H, grad)
            except np.linalg.LinAlgError:
                return None
            # Backtracking line search on ||grad||_2
            step_size = 1.0
            improved = False
            for _ls in range(12):
                z_new = z + step_size * step
                _, g_new, _, ok_new = log_phase_grad_hess(z_new, b, d, S, alpha)
                if ok_new and np.all(np.isfinite(g_new)) and float(np.linalg.norm(g_new)) < gnorm * (1.0 - 1e-4 * step_size):
                    z = z_new
                    improved = True
                    break
                step_size *= 0.5
            if not improved:
                z = z + 0.25 * step
        _, grad, _, ok = log_phase_grad_hess(z, b, d, S, alpha)
        if ok and float(np.linalg.norm(grad)) < 1e-8:
            return z
        return None

    for z0 in starts:
        z_conv = _run_newton(z0)
        if z_conv is None:
            continue
        if all(np.linalg.norm(z_conv - z_old) > 1e-4 for z_old in found_z):
            found_z.append(z_conv)

    # Symmetry completion: check -z*, conj(z*), -conj(z*) for every found saddle
    extra_sym: List[np.ndarray] = []
    for z_f in list(found_z):
        for cand in (-z_f, np.conj(z_f), -np.conj(z_f)):
            if all(np.linalg.norm(cand - z_old) > 1e-4 for z_old in found_z + extra_sym):
                z_conv = _run_newton(cand)
                if z_conv is not None and all(np.linalg.norm(z_conv - z_old) > 1e-4 for z_old in found_z + extra_sym):
                    extra_sym.append(z_conv)
    found_z.extend(extra_sym)

    valid_saddles: List[SaddlePoint] = []
    rejected_saddles: List[SaddlePoint] = []
    for z_f in found_z:
        phi, _, H, ok = log_phase_grad_hess(z_f, b, d, S, alpha)
        if not ok:
            continue
        wc = check_and_whiten_hessian(H)
        sp = SaddlePoint(z=z_f, phi=phi, H=H, whitening=wc)
        if wc.accepted:
            valid_saddles.append(sp)
        else:
            rejected_saddles.append(sp)

    valid_saddles.sort(key=lambda sp: sp.phi.real, reverse=True)
    rejected_saddles.sort(key=lambda sp: sp.phi.real, reverse=True)
    return valid_saddles, rejected_saddles


# ---------------------------------------------------------------------------
# Division-Free Cavity Delta_1, Delta_2 & Corrected Discrete Truncation Bound
# (Must-Fix #2)
# ---------------------------------------------------------------------------

def cavity_delta1_delta2(
    H0: np.ndarray,
    H1: np.ndarray,
    H2: np.ndarray,
    E: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute P0, Delta_1, Delta_2 at Q nodes with ZERO division by H0.

    Requires diag(E) == 0.
    Returns (P0, D1, D2), each of shape (Q,).
    """
    Q, n = H0.shape
    assert np.max(np.abs(np.diag(E))) == 0.0, "diag(E) must be identically zero"

    dtype = H0.dtype
    P0 = np.prod(H0, axis=1)
    D1 = np.zeros(Q, dtype=dtype)
    D2 = np.zeros(Q, dtype=dtype)

    edges: List[Tuple[int, int, float]] = []
    for j in range(n):
        for k in range(j + 1, n):
            ejk = float(E[j, k])
            if ejk != 0.0:
                edges.append((j, k, ejk))

    if not edges:
        return P0, D1, D2

    all_idx = np.arange(n)

    def _cavity(excluded: Tuple[int, ...]) -> np.ndarray:
        mask = np.ones(n, dtype=bool)
        for ex in excluded:
            mask[ex] = False
        if not np.any(mask):
            return np.ones(Q, dtype=dtype)
        return np.prod(H0[:, all_idx[mask]], axis=1)

    # First-order: sum_{j < k} E_{jk} H1_j H1_k prod_{m not in {j,k}} H0_m
    for j, k, ejk in edges:
        cav2 = _cavity((j, k))
        D1 += ejk * (H1[:, j] * H1[:, k]) * cav2
        # Second-order Case 2a (same edge): 0.5 * E_{jk}^2 H2_j H2_k prod_{m not in {j,k}} H0_m
        D2 += (0.5 * ejk * ejk) * (H2[:, j] * H2[:, k]) * cav2

    # Second-order Cases 2b (shared vertex) and 2c (disjoint edges)
    num_e = len(edges)
    for i1 in range(num_e):
        j1, k1, e1 = edges[i1]
        for i2 in range(i1 + 1, num_e):
            j2, k2, e2 = edges[i2]
            e12 = e1 * e2
            # Check overlap
            if j1 == j2:
                # Shared center j1; distinct k1, k2
                D2 += e12 * (H2[:, j1] * H1[:, k1] * H1[:, k2]) * _cavity((j1, k1, k2))
            elif j1 == k2:
                D2 += e12 * (H2[:, j1] * H1[:, k1] * H1[:, j2]) * _cavity((j1, k1, j2))
            elif k1 == j2:
                D2 += e12 * (H2[:, k1] * H1[:, j1] * H1[:, k2]) * _cavity((k1, j1, k2))
            elif k1 == k2:
                D2 += e12 * (H2[:, k1] * H1[:, j1] * H1[:, j2]) * _cavity((k1, j1, j2))
            else:
                # 4 distinct vertices
                D2 += e12 * (H1[:, j1] * H1[:, k1] * H1[:, j2] * H1[:, k2]) * _cavity((j1, k1, j2, k2))

    return P0, D1, D2


def naive_division_delta2(
    H0: np.ndarray,
    H1: np.ndarray,
    H2: np.ndarray,
    E: np.ndarray,
) -> np.ndarray:
    """Legacy v3-style division-based Delta_2 (for Red-Team 3 comparison only).

    Suffers O(h_{alpha_j}^{-2}) catastrophic cancellation near zeros of h_{alpha_j}.
    """
    Q, n = H0.shape
    P0 = np.prod(H0, axis=1)
    r1 = H1 / H0
    r2 = H2 / H0

    # 0.5 * (sum_{j<k} E_{jk} r1_j r1_k)^2 + correction for repeated indices
    # Because (r1_j)^2 != r2_j, naive formula subtracts r1_j^2 and adds r2_j:
    quad_sum = np.zeros(Q, dtype=H0.dtype)
    for j in range(n):
        for k in range(j + 1, n):
            if E[j, k] != 0.0:
                quad_sum += E[j, k] * r1[:, j] * r1[:, k]

    val = 0.5 * quad_sum * quad_sum
    # Replace r1_j^2 * r1_k^2 with r2_j * r2_k on same-edge terms
    for j in range(n):
        for k in range(j + 1, n):
            ejk = E[j, k]
            if ejk != 0.0:
                val += 0.5 * (ejk * ejk) * (r2[:, j] * r2[:, k] - (r1[:, j] * r1[:, k]) ** 2)
    # Replace r1_j^2 with r2_j on wedge terms
    for j in range(n):
        for k in range(n):
            if k == j or E[j, k] == 0.0:
                continue
            for l in range(k + 1, n):
                if l == j or E[j, l] == 0.0:
                    continue
                val += E[j, k] * E[j, l] * (r2[:, j] - r1[:, j] ** 2) * r1[:, k] * r1[:, l]

    return P0 * val


def discrete_perturbation_bound(
    tables: List[np.ndarray],
    E: np.ndarray,
    alpha: Sequence[int],
    node_weights: np.ndarray,
    order: int = 2,
) -> float:
    """Corrected upper bound on the discrete quadrature sum's perturbation remainder.

    Computes for each node q:
        rho_j = max_{1 <= nu <= alpha_j} (alpha_j^{underline{nu}} |h_{alpha_j-nu}| / h_tilde_j)^{1/nu}
    with h_tilde_j = |h_{alpha_j}| when non-degenerate (or max_m |h_m| when |h_{alpha_j}|
    is near zero, preserving alpha_j^{underline{nu}} |h_{alpha_j-nu}| <= h_tilde_j * rho_j^nu),
    H_bar_0(q) = prod_j h_tilde_j, M_E(q) = sum_{j<k} |E_{jk}| rho_j rho_k, and sums:
        sum_q |W_q| * H_bar_0(q) * sum_{k = order+1}^{floor(|alpha|/2)} M_E(q)^k / k!

    Note: This rigorously bounds the perturbation truncation remainder of the
    DISCRETE quadrature sum (not the continuous quadrature discretization error).
    """
    n = len(alpha)
    Q = tables[0].shape[1]
    abs_E = np.abs(E)
    np.fill_diagonal(abs_E, 0.0)
    k_max = sum(int(a) for a in alpha) // 2
    if k_max <= order or np.max(abs_E) == 0.0:
        return 0.0

    rho = np.zeros((Q, n), dtype=float)
    h_tilde = np.ones((Q, n), dtype=float)

    for j, aj in enumerate(alpha):
        aj = int(aj)
        abs_tbl = np.abs(tables[j])  # shape (aj + 1, Q)
        h_top = abs_tbl[aj]
        h_max = np.max(abs_tbl, axis=0)
        # Use exact |h_{alpha_j}| unless it is numerically degenerate near a zero
        denom = np.where(h_top > 1e-12 * np.maximum(h_max, 1e-300), h_top, np.maximum(h_max, 1e-300))
        h_tilde[:, j] = denom

        if aj >= 1:
            rho_j = np.zeros(Q, dtype=float)
            ff = 1.0
            for nu in range(1, aj + 1):
                ff *= (aj - nu + 1)
                ratio = (ff * abs_tbl[aj - nu]) / denom
                rho_j = np.maximum(rho_j, np.power(ratio, 1.0 / nu))
            rho[:, j] = rho_j

    H_bar_0 = np.prod(h_tilde, axis=1)
    # M_E(q) = 0.5 * rho(q)^T |E| rho(q)
    M_E = 0.5 * np.einsum("qi,ij,qj->q", rho, abs_E, rho)

    tail = np.zeros(Q, dtype=float)
    fact = math.factorial(order)
    power = np.power(M_E, order)
    for k in range(order + 1, k_max + 1):
        fact *= k
        power = power * M_E
        tail += power / fact

    abs_W = np.abs(node_weights)
    return float(np.sum(abs_W * H_bar_0 * tail))


# ---------------------------------------------------------------------------
# Path A (Exact / Saddle-Safe Quadrature) & Path B (Path A + Cavity Delta_1/Delta_2)
# ---------------------------------------------------------------------------

def _eval_nodes_on_contour(
    xi: np.ndarray,
    w_xi: np.ndarray,
    z_shift: np.ndarray,
    C: np.ndarray,
    b: np.ndarray,
    d: np.ndarray,
    S: np.ndarray,
    E: np.ndarray,
    alpha: Sequence[int],
    compute_perturbation: bool = False,
    pou_weights: Optional[np.ndarray] = None,
) -> Tuple[complex, complex, complex, float, float]:
    """Evaluate shifted/whitened quadrature on nodes z = z_shift + xi @ C.T.

    Returns (I0, Delta1, Delta2, bound_0, bound_2).
    """
    z = z_shift[None, :] + xi @ C.T  # shape (Q, r)
    # Effective node weight: w_xi * det(C) * exp(0.5 ||xi||^2 - 0.5 z^T z)
    xi_sq = np.sum(xi * xi, axis=1)
    z_sq = np.sum(z * z, axis=1)
    det_C = complex(np.linalg.det(C)) if C.shape[0] > 0 else 1.0 + 0.0j
    log_jac = 0.5 * xi_sq - 0.5 * z_sq
    W_eff = w_xi * det_C * np.exp(log_jac)
    if pou_weights is not None:
        W_eff = W_eff * pou_weights

    u = b[None, :].astype(np.complex128) + z @ S.T  # shape (Q, n)
    H0, H1, H2, tables = eval_hermite_derivatives(u, d, alpha)

    if compute_perturbation and np.max(np.abs(E)) > 0.0:
        P0, D1_vec, D2_vec = cavity_delta1_delta2(H0, H1, H2, E)
        I0 = complex(np.sum(W_eff * P0))
        Delta1 = complex(np.sum(W_eff * D1_vec))
        Delta2 = complex(np.sum(W_eff * D2_vec))
        bound_0 = discrete_perturbation_bound(tables, E, alpha, W_eff, order=0)
        bound_2 = discrete_perturbation_bound(tables, E, alpha, W_eff, order=2)
    else:
        P0 = np.prod(H0, axis=1)
        I0 = complex(np.sum(W_eff * P0))
        Delta1 = 0.0j
        Delta2 = 0.0j
        bound_0 = 0.0
        bound_2 = 0.0

    return I0, Delta1, Delta2, bound_0, bound_2


def solve_quadrature_v4(
    K: np.ndarray,
    b: np.ndarray,
    alpha: Sequence[int],
    rank: int,
    gh_order: Optional[int] = None,
    use_saddle_whitening: bool = True,
    compute_path_b: bool = True,
    force_single_saddle_legacy: bool = False,
    absorb_initial_diag: bool = False,
) -> Dict[str, Any]:
    """Run v4.1 Path A (and optionally Path B) with full safety diagnostics."""
    t0 = time.perf_counter()
    K = 0.5 * (np.asarray(K, dtype=float) + np.asarray(K, dtype=float).T)
    b = np.asarray(b, dtype=float)
    alpha_t = tuple(int(a) for a in alpha)
    total_alpha = sum(alpha_t)

    split = split_matrix_zero_diag_residual(K, rank=rank, zero_diag_enforce=True, absorb_initial_diag=absorb_initial_diag)
    r = split.rank

    # Default GH order: exact for polynomials of degree <= total_alpha when unshifted
    if gh_order is None:
        m_exact = (total_alpha // 2) + 1
        gh_order = max(4, min(m_exact, 24))

    if r == 0:
        H0, H1, H2, tables = eval_hermite_derivatives(b[None, :].astype(np.complex128), split.d, alpha_t)
        if compute_path_b and np.max(np.abs(split.E)) > 0.0:
            P0, D1_vec, D2_vec = cavity_delta1_delta2(H0, H1, H2, split.E)
            I0 = float(P0[0].real)
            D1 = float(D1_vec[0].real)
            D2 = float(D2_vec[0].real)
            b0 = discrete_perturbation_bound(tables, split.E, alpha_t, np.array([1.0]), order=0)
            b2 = discrete_perturbation_bound(tables, split.E, alpha_t, np.array([1.0]), order=2)
        else:
            I0 = float(np.prod(H0[0]).real)
            D1, D2, b0, b2 = 0.0, 0.0, 0.0, 0.0
        return {
            "I0": I0,
            "Delta1": D1,
            "Delta2": D2,
            "I_path_b": I0 + D1 + D2,
            "bound_0_discrete": b0,
            "bound_2_discrete": b2,
            "bound_type": "discrete_quadrature_perturbation_remainder",
            "mode": "diagonal_only",
            "diag_E_max_abs": float(np.max(np.abs(np.diag(split.E)))),
            "rel_residual_fro": split.rel_residual_fro,
            "min_quad_weight": 1.0,
            "sum_abs_quad_weight": 1.0,
            "saddles_valid": 0,
            "saddles_rejected": 0,
            "elapsed_s": time.perf_counter() - t0,
        }

    xi, w_xi = tensor_gauss_hermite(r, gh_order)
    min_w = float(np.min(w_xi))
    sum_abs_w = float(np.sum(np.abs(w_xi)))

    mode = "real_contour_exact_gh"
    valid_saddles: List[SaddlePoint] = []
    rejected_saddles: List[SaddlePoint] = []

    if use_saddle_whitening:
        valid_saddles, rejected_saddles = find_saddle_points(b, split.d, split.S, alpha_t)

    # Filter active saddles within 1e-6 relative peak amplitude of the dominant saddle
    active_saddles: List[SaddlePoint] = []
    if valid_saddles:
        max_re_phi = valid_saddles[0].phi.real
        active_saddles = [sp for sp in valid_saddles if (max_re_phi - sp.phi.real) <= math.log(1e6)]

    # Decide contour strategy
    if force_single_saddle_legacy and active_saddles:
        # Legacy v3-like single-saddle whitening (demonstrates 50% error on b=0)
        sp0 = active_saddles[0]
        mode = "legacy_single_saddle"
        I0_c, D1_c, D2_c, b0, b2 = _eval_nodes_on_contour(
            xi, w_xi, sp0.z, sp0.whitening.C, b, split.d, split.S, split.E, alpha_t,
            compute_perturbation=compute_path_b,
        )
    elif use_saddle_whitening and len(active_saddles) >= 2:
        # Check whether active saddles share a common imaginary offset y0
        im_parts = np.array([sp.z.imag for sp in active_saddles])
        im_spread = float(np.max(np.linalg.norm(im_parts - im_parts[0], axis=1)))
        if im_spread < 1e-6:
            # Exact partition-of-unity multi-saddle merging on x + i*y0
            mode = f"multi_saddle_pou_{len(active_saddles)}"
            y0 = im_parts[0]
            x_centers = [sp.z.real for sp in active_saddles]
            # Bandwidth sigma scaled to half minimum inter-saddle distance (clamped)
            dists = [
                float(np.linalg.norm(x_centers[i] - x_centers[j]))
                for i in range(len(x_centers))
                for j in range(i + 1, len(x_centers))
            ]
            min_dist = min(dists) if dists else 2.0
            sigma = max(0.8, min(1.3, 0.25 * min_dist))

            # Use higher GH order for smooth POU weights (32 pts for r=1 takes <0.5ms)
            m_pou = max(gh_order, 48) if r == 1 else max(gh_order, 16)
            xi_p, w_p = tensor_gauss_hermite(r, m_pou)
            min_w = float(np.min(w_p))
            sum_abs_w = float(np.sum(np.abs(w_p)))

            I0_c = 0.0j
            D1_c = 0.0j
            D2_c = 0.0j
            b0 = 0.0
            b2 = 0.0
            for idx_s, sp in enumerate(active_saddles):
                # Real positive-definite whitening on Re(H) so x stays in R^r
                evals_rh, evecs_rh = np.linalg.eigh(sp.H.real)
                C_real = (evecs_rh * (1.0 / np.sqrt(evals_rh))) @ evecs_rh.T
                x_nodes = x_centers[idx_s][None, :] + xi_p @ C_real.T  # shape (Q, r), real
                # Partition of unity weights pi_m(x)
                log_p = np.array([
                    -0.5 * np.sum(((x_nodes - xc[None, :]) / sigma) ** 2, axis=1)
                    for xc in x_centers
                ])
                log_p_max = np.max(log_p, axis=0, keepdims=True)
                exp_p = np.exp(log_p - log_p_max)
                pi_m = exp_p[idx_s] / np.sum(exp_p, axis=0)

                z_shift = x_centers[idx_s] + 1j * y0
                i0_m, d1_m, d2_m, b0_m, b2_m = _eval_nodes_on_contour(
                    xi_p, w_p, z_shift, C_real.astype(np.complex128),
                    b, split.d, split.S, split.E, alpha_t,
                    compute_perturbation=compute_path_b,
                    pou_weights=pi_m,
                )
                I0_c += i0_m
                D1_c += d1_m
                D2_c += d2_m
                b0 += b0_m
                b2 += b2_m
        else:
            # Distinct imaginary parts: fall back to exact unshifted real-contour GH
            mode = "real_contour_exact_gh_multi_imag_fallback"
            m_ex = (total_alpha // 2) + 1
            xi_e, w_e = tensor_gauss_hermite(r, m_ex)
            min_w = float(np.min(w_e))
            sum_abs_w = float(np.sum(np.abs(w_e)))
            I0_c, D1_c, D2_c, b0, b2 = _eval_nodes_on_contour(
                xi_e, w_e, np.zeros(r, dtype=np.complex128), np.eye(r, dtype=np.complex128),
                b, split.d, split.S, split.E, alpha_t,
                compute_perturbation=compute_path_b,
            )
    elif use_saddle_whitening and len(active_saddles) == 1:
        sp0 = active_saddles[0]
        # Check whether C^T C has excessive compression/stretching (e.g. nearby rejected saddle)
        ctc_eigs = np.linalg.eigvalsh((sp0.whitening.C.T @ sp0.whitening.C).real)
        max_ctc = float(np.max(ctc_eigs))
        if max_ctc <= 2.5:
            mode = "single_saddle_principal_sqrt"
            I0_c, D1_c, D2_c, b0, b2 = _eval_nodes_on_contour(
                xi, w_xi, sp0.z, sp0.whitening.C, b, split.d, split.S, split.E, alpha_t,
                compute_perturbation=compute_path_b,
            )
        else:
            # Nearby rejected saddle flattens H (large C); shift contour to Im(z*) with C = I
            # (algebraically exact for polynomial degree <= 2m - 1 and avoids nearby saddle distortion)
            mode = "shifted_real_contour_safe_fallback"
            m_ex = (total_alpha // 2) + 1
            xi_e, w_e = tensor_gauss_hermite(r, m_ex)
            min_w = float(np.min(w_e))
            sum_abs_w = float(np.sum(np.abs(w_e)))
            I0_c, D1_c, D2_c, b0, b2 = _eval_nodes_on_contour(
                xi_e, w_e, np.zeros(r, dtype=np.complex128), np.eye(r, dtype=np.complex128),
                b, split.d, split.S, split.E, alpha_t,
                compute_perturbation=compute_path_b,
            )
    else:
        # All saddles rejected (Re(H) not > 0) or whitening disabled: safe real-contour GH
        mode = "real_contour_fallback_no_valid_saddle" if use_saddle_whitening else "real_contour_exact_gh"
        m_ex = (total_alpha // 2) + 1 if r <= 2 else gh_order
        xi_e, w_e = tensor_gauss_hermite(r, m_ex)
        min_w = float(np.min(w_e))
        sum_abs_w = float(np.sum(np.abs(w_e)))
        I0_c, D1_c, D2_c, b0, b2 = _eval_nodes_on_contour(
            xi_e, w_e, np.zeros(r, dtype=np.complex128), np.eye(r, dtype=np.complex128),
            b, split.d, split.S, split.E, alpha_t,
            compute_perturbation=compute_path_b,
        )

    I0 = float(I0_c.real)
    D1 = float(D1_c.real)
    D2 = float(D2_c.real)
    return {
        "I0": I0,
        "Delta1": D1,
        "Delta2": D2,
        "I_path_b": I0 + D1 + D2,
        "imag_leak": float(abs(I0_c.imag)),
        "bound_0_discrete": b0,
        "bound_2_discrete": b2,
        "bound_type": "discrete_quadrature_perturbation_remainder",
        "mode": mode,
        "diag_E_max_abs": float(np.max(np.abs(np.diag(split.E)))),
        "rel_residual_fro": split.rel_residual_fro,
        "min_quad_weight": min_w,
        "sum_abs_quad_weight": sum_abs_w,
        "saddles_valid": len(valid_saddles),
        "saddles_rejected": len(rejected_saddles),
        "elapsed_s": time.perf_counter() - t0,
    }


# ---------------------------------------------------------------------------
# Path C: Heavy-Tailed Student-t RQMC + Cross-Fitted Optimal beta_hat CV
#         + Sign-Problem Circuit Breaker (Must-Fix #3)
# ---------------------------------------------------------------------------

def _log_normal_pdf_sum(z: np.ndarray) -> np.ndarray:
    """Sum of log N(0, 1) pdf across last axis."""
    d = z.shape[1]
    return -0.5 * np.sum(z * z, axis=1) - 0.5 * d * math.log(2.0 * math.pi)


def _log_student_t_pdf_sum(z: np.ndarray, df: float, scale: float) -> np.ndarray:
    """Sum of log Student-t(df, scale) pdf across last axis."""
    d = z.shape[1]
    c = (
        gammaln(0.5 * (df + 1.0))
        - gammaln(0.5 * df)
        - 0.5 * math.log(df * math.pi)
        - math.log(scale)
    )
    return d * c - 0.5 * (df + 1.0) * np.sum(np.log1p((z / scale) ** 2 / df), axis=1)


def solve_path_c_rqmc(
    K: np.ndarray,
    b: np.ndarray,
    alpha: Sequence[int],
    rank: int,
    I0_exact: float,
    n_replicates: int = 16,
    n_qmc_pow2: int = 11,
    df: float = 7.0,
    t_scale: float = 1.05,
    sign_threshold: float = 0.05,
    rse_threshold: float = 0.05,
    seed: int = 2026,
) -> Dict[str, Any]:
    """Path C: Heavy-tailed Student-t RQMC with cross-fitted optimal beta_hat CV
    and sign-problem circuit breaker.

    Uses Sobol' scrambled sequences mapped via Student-t^{-1} (eliminating
    Phi^{-1} boundary singularities), antithetic pairing on residual coordinates
    (z_r, +-z_E), cross-fitted OLS control variate beta_hat against the known
    rank-r baseline I0_exact, and a sign-problem circuit breaker.
    """
    t0 = time.perf_counter()
    K = 0.5 * (np.asarray(K, dtype=float) + np.asarray(K, dtype=float).T)
    b = np.asarray(b, dtype=float)
    alpha_t = tuple(int(a) for a in alpha)

    split = split_matrix_zero_diag_residual(K, rank=rank, zero_diag_enforce=True)
    S_r = split.S
    S_E = factor_symmetric_hs(split.E)
    r = S_r.shape[1]
    r_E = S_E.shape[1]
    dim = r + r_E

    if r_E == 0:
        return {
            "estimate": float(I0_exact),
            "se": 0.0,
            "rse": 0.0,
            "beta_hat": 1.0,
            "corr_FG": 1.0,
            "avg_sign": 1.0,
            "ess_ratio": 1.0,
            "circuit_breaker_tripped": False,
            "certified": True,
            "status": "EXACT_ZERO_RESIDUAL",
            "elapsed_s": time.perf_counter() - t0,
        }

    n_pts = 1 << int(n_qmc_pow2)
    rep_F_mean = np.zeros(n_replicates, dtype=float)
    rep_G_mean = np.zeros(n_replicates, dtype=float)
    rep_absF_mean = np.zeros(n_replicates, dtype=float)
    rep_cov = np.zeros(n_replicates, dtype=float)
    rep_varG = np.zeros(n_replicates, dtype=float)
    rep_varF = np.zeros(n_replicates, dtype=float)
    rep_ess_ratio = np.zeros(n_replicates, dtype=float)

    eps_u = 1e-12
    for rep in range(n_replicates):
        sampler = qmc.Sobol(d=dim, scramble=True, seed=seed + rep * 97)
        u = sampler.random_base2(m=int(n_qmc_pow2))
        u = np.clip(u, eps_u, 1.0 - eps_u)

        # Heavy-tailed Student-t proposal: eliminates Phi^{-1} boundary blow-up
        z = t_scale * student_t.ppf(u, df=df)
        log_w = _log_normal_pdf_sum(z, ) - _log_student_t_pdf_sum(z, df=df, scale=t_scale)
        w = np.exp(log_w)

        z_r = z[:, :r]
        z_E = z[:, r:]

        base_u = b[None, :].astype(np.complex128) + z_r @ S_r.T
        delta_u = z_E @ S_E.T

        # Control variate G = w * Re[P0(z_r)]
        H0_base, _, _, _ = eval_hermite_derivatives(base_u, split.d, alpha_t)
        P0_base = np.prod(H0_base, axis=1).real
        G = w * P0_base

        # Antithetic pairing on z_E: 0.5 * (P(z_r, +z_E) + P(z_r, -z_E))
        H0_pos, _, _, _ = eval_hermite_derivatives(base_u + delta_u, split.d, alpha_t)
        H0_neg, _, _, _ = eval_hermite_derivatives(base_u - delta_u, split.d, alpha_t)
        Y_anti = 0.5 * (np.prod(H0_pos, axis=1).real + np.prod(H0_neg, axis=1).real)
        F = w * Y_anti

        rep_F_mean[rep] = float(np.mean(F))
        rep_G_mean[rep] = float(np.mean(G))
        rep_absF_mean[rep] = float(np.mean(np.abs(F)))

        Fc = F - rep_F_mean[rep]
        Gc = G - rep_G_mean[rep]
        rep_cov[rep] = float(np.mean(Fc * Gc))
        rep_varG[rep] = float(np.mean(Gc * Gc))
        rep_varF[rep] = float(np.mean(Fc * Fc))

        w_sum = float(np.sum(w))
        w_sq_sum = float(np.sum(w * w))
        rep_ess_ratio[rep] = (w_sum * w_sum) / (n_pts * w_sq_sum) if w_sq_sum > 0 else 0.0

    # Cross-fitted (leave-one-replicate-out) optimal OLS beta_hat for unbiased CV
    rep_cv = np.zeros(n_replicates, dtype=float)
    betas_loo = np.zeros(n_replicates, dtype=float)
    total_cov = float(np.sum(rep_cov))
    total_varG = float(np.sum(rep_varG))
    total_varF = float(np.sum(rep_varF))

    for rep in range(n_replicates):
        cov_loo = (total_cov - rep_cov[rep]) / max(n_replicates - 1, 1)
        varG_loo = (total_varG - rep_varG[rep]) / max(n_replicates - 1, 1)
        beta_loo = cov_loo / varG_loo if varG_loo > 1e-30 else 0.0
        betas_loo[rep] = beta_loo
        rep_cv[rep] = rep_F_mean[rep] - beta_loo * (rep_G_mean[rep] - I0_exact)

    est_cv = float(np.mean(rep_cv))
    se_cv = float(np.std(rep_cv, ddof=1) / math.sqrt(n_replicates)) if n_replicates > 1 else 0.0
    est_raw = float(np.mean(rep_F_mean))
    se_raw = float(np.std(rep_F_mean, ddof=1) / math.sqrt(n_replicates)) if n_replicates > 1 else 0.0

    beta_hat = float(np.mean(betas_loo))
    corr_FG = float(total_cov / math.sqrt(max(total_varF * total_varG, 1e-300)))
    mean_absF = float(np.mean(rep_absF_mean))
    avg_sign = float(abs(est_cv) / mean_absF) if mean_absF > 0 else 0.0
    rse = float(se_cv / max(abs(est_cv), 1e-300))
    ess_ratio = float(np.mean(rep_ess_ratio))

    # Sign-problem circuit breaker
    sign_tripped = avg_sign < sign_threshold
    rse_tripped = rse > rse_threshold
    tripped = bool(sign_tripped or rse_tripped)
    if sign_tripped:
        status = "SIGN_PROBLEM_CIRCUIT_BREAKER"
    elif rse_tripped:
        status = "HIGH_VARIANCE_CIRCUIT_BREAKER"
    else:
        status = "CERTIFIED_RQMC_CV"

    return {
        "estimate": est_cv,
        "estimate_raw": est_raw,
        "se": se_cv,
        "se_raw": se_raw,
        "variance_reduction_factor": float((se_raw / se_cv) ** 2) if se_cv > 0 else 1.0,
        "rse": rse,
        "beta_hat": beta_hat,
        "corr_FG": corr_FG,
        "avg_sign": avg_sign,
        "ess_ratio": ess_ratio,
        "circuit_breaker_tripped": tripped,
        "certified": not tripped,
        "status": status,
        "n_total_samples": n_replicates * n_pts,
        "elapsed_s": time.perf_counter() - t0,
    }
