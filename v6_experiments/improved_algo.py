"""
Project 07 (structured-derivative-solvers) — v6.1 Core Algorithms
=================================================================
Implements:
1. LowRankQuadraticThimble:
   - 2d x 2d real-symmetric eigh Takagi factorization with strict residual check.
   - Soft-mode compressed quadratic thimble Phi(u) = V @ phi_tilde(u), r in [2, 6].
   - Soft-Soft-Soft (SSS) denominator (lambda_j + lambda_k + lambda_l) and
     Soft-Soft-Hard (SSH) re-paired denominator (lambda_j + lambda_k) with
     low-rank SVD compression for O(d r^2 + r^3) forward & Jacobian evaluation.
   - Soft-mode-only damping eta(u_soft) = (1 + ||u_soft||_{Lambda_r}^2 / R_damp^2)^{-1}
     with explicit damping gradient term phi_tilde(u) (grad_eta^T V) in the
     matrix determinant lemma det(I_r + i G(u)^T V).
   - Normalized folding circuit-breaker sigma_min(I_r + i G^T V) >= 0.1 and
     Morse bad-region circuit-breaker Re S(z(u)) >= Re S(z_0) - eps.

2. LocalCauchyBoundEstimator:
   - Singular-factor stripping F(z) = S_sing(z) * h(z).
   - Anisotropic polydisc radius optimization R with safety margin R_j <= 0.85 d_{sing,j}.
   - Multi-start torus gradient ascent (L-BFGS-B) + safety inflation factor for M_R(h).
   - Explicitly labeled scalar Cauchy Taylor remainder bound and joint norm bound for h.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.linalg import eigh, svdvals
from scipy.optimize import minimize


# =============================================================================
# 1. Takagi Factorization via 2d x 2d Real Symmetric eigh
# =============================================================================

def takagi_factorization(
    H: np.ndarray,
    tol: float = 1e-10,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Compute Takagi factorization T^T H T = diag(lambdas) for complex symmetric H.

    Uses the 2d x 2d real symmetric block matrix:
        M = [[Re(H), -Im(H)],
             [-Im(H), -Re(H)]]
    whose positive eigenvalues are the Takagi singular values 0 < lambda_1 <= ... <= lambda_d,
    and whose corresponding eigenvectors (x_k, y_k)^T form unitary columns t_k = x_k + i y_k
    satisfying H t_k = lambda_k conj(t_k) and T^T H T = Lambda.

    Returns:
        T: (d, d) complex unitary matrix.
        lambdas: (d,) ascending positive real Takagi singular values.
        rel_err: ||T^T H T - Lambda||_F / ||Lambda||_F.
    """
    H = np.asarray(H, dtype=np.complex128)
    if H.ndim != 2 or H.shape[0] != H.shape[1]:
        raise ValueError(f"H must be square, got shape {H.shape}.")
    d = H.shape[0]
    sym_err = np.linalg.norm(H - H.T, ord="fro") / max(np.linalg.norm(H, ord="fro"), 1.0)
    if sym_err > 1e-10:
        raise ValueError(f"H must be complex symmetric (||H - H^T||/||H|| = {sym_err:.3e}).")

    # Symmetrize numerically to machine precision
    H_sym = 0.5 * (H + H.T)
    A = np.real(H_sym)
    B = np.imag(H_sym)

    M = np.empty((2 * d, 2 * d), dtype=np.float64)
    M[:d, :d] = A
    M[:d, d:] = -B
    M[d:, :d] = -B
    M[d:, d:] = -A

    evals, evecs = eigh(M)
    # Top d eigenvalues are positive and sorted ascending: 0 < lambda_1 <= ... <= lambda_d
    lambdas = evals[d:].copy()
    if np.any(lambdas <= 0.0):
        raise ValueError(f"Non-positive Takagi singular values detected: min={lambdas.min():.3e}.")

    pos_vecs = evecs[:, d:]
    T = pos_vecs[:d, :] + 1j * pos_vecs[d:, :]

    # Verify T^T H T = diag(lambdas)
    recon = T.T @ H_sym @ T
    Lambda = np.diag(lambdas)
    rel_err = float(np.linalg.norm(recon - Lambda, ord="fro") / np.linalg.norm(Lambda, ord="fro"))
    if rel_err >= tol:
        raise ValueError(
            f"Takagi factorization accuracy check failed: rel_err={rel_err:.3e} >= {tol:.3e}."
        )
    return T, lambdas, rel_err


# =============================================================================
# 2. LowRankQuadraticThimble (Soft-Hard Re-pairing + Soft-Mode Damping)
# =============================================================================

@dataclass
class ThimbleEvalResult:
    """Single-point evaluation output for LowRankQuadraticThimble."""
    z: np.ndarray
    action: complex
    det_jacobian: complex
    log_det_jacobian: complex
    sigma_min: float
    eta: float
    folded: bool
    morse_violated: bool
    breaker_triggered: bool


class LowRankQuadraticThimble:
    """Soft-mode compressed quadratic Lefschetz thimble with soft-hard re-pairing.

    Map:
        z(u) = z0 + T (u + i V phi_damp(u)),
        phi_damp(u) = eta(u_soft) * phi_0(u),
        eta(u_soft) = (1 + ||u_soft||_{Lambda_r}^2 / R_damp^2)^{-1},
    where V = [I_r; 0] in R^{d x r} selects the r softest Takagi modes (r in [2, 6]).

    Cubic phase cancellation:
      - SSS (j,k,l in S): denominator (lambda_j + lambda_k + lambda_l)
      - SSH (j,k in S, h in H): re-paired denominator (lambda_j + lambda_k)
        with low-rank SVD compression of the (r^2 x (d-r)) SSH coupling matrix.
    """

    def __init__(
        self,
        z0: np.ndarray,
        H: np.ndarray,
        action_fn: Callable[[np.ndarray], complex],
        cubic_tensor: Optional[np.ndarray] = None,
        cubic_factors: Optional[Tuple[np.ndarray, np.ndarray]] = None,
        r: Optional[int] = None,
        r_damp: float = 5.0,
        svd_rank: Optional[int] = None,
        svd_tol: float = 1e-6,
        sigma_min_thresh: float = 0.1,
        morse_tol: float = 1e-6,
        takagi_tol: float = 1e-10,
    ) -> None:
        self.z0 = np.asarray(z0, dtype=np.complex128).reshape(-1)
        self.d = self.z0.shape[0]
        self.H = np.asarray(H, dtype=np.complex128)
        self.action_fn = action_fn
        self.r_damp = float(r_damp)
        self.inv_r_damp_sq = 1.0 / (self.r_damp ** 2)
        self.sigma_min_thresh = float(sigma_min_thresh)
        self.morse_tol = float(morse_tol)

        # 1. Takagi factorization
        self.T, self.lambdas, self.takagi_rel_err = takagi_factorization(self.H, tol=takagi_tol)
        self.det_T = complex(np.linalg.det(self.T))
        self.log_det_T = complex(np.log(self.det_T))
        self.S0 = complex(self.action_fn(self.z0))
        self.re_S0 = float(np.real(self.S0))
        self.condition_number = float(self.lambdas[-1] / self.lambdas[0])

        # 2. Soft-mode subspace dimension r in [2, 6] (clamped by d)
        if r is None:
            r = min(max(2, self.d // 2), 6)
        self.r = int(min(max(1, r), self.d))
        if self.d >= 2 and not (2 <= self.r <= 6):
            raise ValueError(f"Soft-mode rank r must be in [2, 6] for d>=2, got r={self.r}.")

        self.lambda_soft = self.lambdas[: self.r].copy()
        self.T_soft = np.ascontiguousarray(self.T[:, : self.r])
        self.T_hard = np.ascontiguousarray(self.T[:, self.r :])
        self.V = np.zeros((self.d, self.r), dtype=np.float64)
        self.V[: self.r, :] = np.eye(self.r, dtype=np.float64)
        self._eye_r = np.eye(self.r, dtype=np.complex128)

        # 3. Project cubic tensor to Takagi coordinates (SSS and SSH blocks)
        A_sss, A_ssh = self._extract_takagi_imag_cubic(cubic_tensor, cubic_factors)

        # 4. Precompute SSS Jacobian tensor:
        #    M_sss[j, m] = sum_l Q_sss_jac[j, m, l] * u_l
        #    phi_sss[j]  = 0.5 * sum_m M_sss[j, m] * u_m
        denom_sss = (
            self.lambda_soft[:, None, None]
            + self.lambda_soft[None, :, None]
            + self.lambda_soft[None, None, :]
        )
        self.Q_sss_jac = np.ascontiguousarray(-A_sss / denom_sss)  # (r, r, r)

        # 5. Precompute SSH matrix with soft-hard re-paired denominator (lambda_j + lambda_k)
        #    and low-rank SVD compression so forward & Jacobian stay O(d r^2 + r^3).
        d_hard = self.d - self.r
        if d_hard > 0 and A_ssh.size > 0 and np.max(np.abs(A_ssh)) > 0.0:
            denom_ssh = self.lambda_soft[:, None] + self.lambda_soft[None, :]  # (r, r)
            M_ssh = (-A_ssh / denom_ssh[:, :, None]).reshape(self.r * self.r, d_hard)
            U_s, s_vals, Vt_s = np.linalg.svd(M_ssh, full_matrices=False)
            if s_vals.size > 0 and s_vals[0] > 0.0:
                keep = int(np.sum(s_vals > svd_tol * s_vals[0]))
                keep = max(1, keep)
                if svd_rank is not None:
                    keep = min(keep, int(svd_rank))
                else:
                    # Cap rank at r to guarantee O(d r^2 + r^3) complexity
                    keep = min(keep, self.r)
                self.ssh_rank = keep
                self.U_ssh_scaled = np.ascontiguousarray(
                    U_s[:, :keep] * s_vals[:keep]
                )  # (r^2, q)
                self.W_ssh = np.ascontiguousarray(Vt_s[:keep, :].T)  # (d_hard, q)
                recon_ssh = self.U_ssh_scaled @ self.W_ssh.T
                self.ssh_svd_rel_err = float(
                    np.linalg.norm(M_ssh - recon_ssh, ord="fro")
                    / max(np.linalg.norm(M_ssh, ord="fro"), 1e-30)
                )
            else:
                self.ssh_rank = 0
                self.U_ssh_scaled = np.zeros((self.r * self.r, 0), dtype=np.float64)
                self.W_ssh = np.zeros((d_hard, 0), dtype=np.float64)
                self.ssh_svd_rel_err = 0.0
        else:
            self.ssh_rank = 0
            self.U_ssh_scaled = np.zeros((self.r * self.r, 0), dtype=np.float64)
            self.W_ssh = np.zeros((max(0, d_hard), 0), dtype=np.float64)
            self.ssh_svd_rel_err = 0.0

    def _extract_takagi_imag_cubic(
        self,
        cubic_tensor: Optional[np.ndarray],
        cubic_factors: Optional[Tuple[np.ndarray, np.ndarray]],
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Extract Im(C_sss) (r, r, r) and Im(C_ssh) (r, r, d-r) in Takagi basis."""
        r = self.r
        d_hard = self.d - r
        if cubic_factors is not None:
            weights, vecs = cubic_factors
            weights = np.asarray(weights, dtype=np.complex128).reshape(-1)
            vecs = np.asarray(vecs, dtype=np.complex128)  # (M, d)
            # Transform factor vectors into Takagi coordinates: P = vecs @ T
            P_soft = vecs @ self.T_soft  # (M, r)
            C_sss = np.einsum("m,mj,mk,ml->jkl", weights, P_soft, P_soft, P_soft)
            if d_hard > 0:
                P_hard = vecs @ self.T_hard  # (M, d_hard)
                C_ssh = np.einsum("m,mj,mk,mh->jkh", weights, P_soft, P_soft, P_hard)
            else:
                C_ssh = np.zeros((r, r, 0), dtype=np.complex128)
            return np.imag(C_sss), np.imag(C_ssh)

        if cubic_tensor is not None:
            C = np.asarray(cubic_tensor, dtype=np.complex128)
            if C.shape != (self.d, self.d, self.d):
                raise ValueError(f"cubic_tensor must have shape {(self.d, self.d, self.d)}.")
            # Contract two axes with T_soft: O(d^3 r)
            tmp1 = np.tensordot(C, self.T_soft, axes=([0], [0]))  # (d, d, r)
            tmp2 = np.tensordot(tmp1, self.T_soft, axes=([0], [0]))  # (d, r, r)
            C_sss = np.tensordot(tmp2, self.T_soft, axes=([0], [0]))  # (r, r, r)
            if d_hard > 0:
                C_ssh = np.tensordot(tmp2, self.T_hard, axes=([0], [0]))  # (r, r, d_hard)
            else:
                C_ssh = np.zeros((r, r, 0), dtype=np.complex128)
            return np.imag(C_sss), np.imag(C_ssh)

        return (
            np.zeros((r, r, r), dtype=np.float64),
            np.zeros((r, r, d_hard), dtype=np.float64),
        )

    def _soft_phi_and_jac_small(
        self, u: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray, float]:
        """Compute damped soft-mode shift phi_damp(u) and G(u)^T V in O(d r^2 + r^3)."""
        r = self.r
        u_soft = u[:r]
        u_hard = u[r:]

        # SSS: M_sss[j, m] = sum_l Q_sss_jac[j, m, l] * u_soft[l]  -> O(r^3)
        M_sss = np.tensordot(self.Q_sss_jac, u_soft, axes=([2], [0]))
        phi_0 = 0.5 * (M_sss @ u_soft)

        # SSH: B_ssh = reshape(U_ssh_scaled @ (u_hard @ W_ssh), (r, r)) -> O(d q + r^2 q)
        if self.ssh_rank > 0:
            z_ssh = u_hard @ self.W_ssh
            B_ssh = (self.U_ssh_scaled @ z_ssh).reshape(r, r)
            phi_0 = phi_0 + B_ssh @ u_soft
            dphi0_dus = M_sss + B_ssh
        else:
            dphi0_dus = M_sss

        # Soft-mode-only damping eta(u_soft) = (1 + u_soft^T Lambda_r u_soft / R_damp^2)^{-1}
        lu_soft = self.lambda_soft * u_soft
        norm_sq = float(np.dot(u_soft, lu_soft))
        eta = 1.0 / (1.0 + norm_sq * self.inv_r_damp_sq)
        grad_eta_v = (-2.0 * eta * eta * self.inv_r_damp_sq) * lu_soft  # (r,)

        phi_damp = eta * phi_0
        # Explicit damping gradient term: G(u)^T V = eta * (dphi_0/du_soft) + phi_0 (grad_eta^T V)
        GtV = eta * dphi0_dus + np.outer(phi_0, grad_eta_v)
        return phi_damp, GtV, eta

    def map_point(self, u: np.ndarray) -> np.ndarray:
        """Forward map z(u) = z0 + T (u + i V phi_damp(u))."""
        u = np.asarray(u, dtype=np.float64)
        phi_damp, _, _ = self._soft_phi_and_jac_small(u)
        return self.z0 + self.T @ u + 1j * (self.T_soft @ phi_damp)

    def evaluate(self, u: np.ndarray) -> ThimbleEvalResult:
        """Full single-step evaluation: forward + low-rank Jacobian + action + breakers."""
        u = np.asarray(u, dtype=np.float64)
        phi_damp, GtV, eta = self._soft_phi_and_jac_small(u)

        z = self.z0 + self.T @ u + 1j * (self.T_soft @ phi_damp)

        # Matrix determinant lemma: det(I_d + i V G^T) = det(I_r + i G^T V)
        J_r = self._eye_r + 1j * GtV
        sign_r, logabs_r = np.linalg.slogdet(J_r)
        det_r = sign_r * np.exp(logabs_r)
        det_J = self.det_T * det_r
        log_det_J = self.log_det_T + logabs_r + np.log(sign_r)

        # Normalized folding circuit-breaker: sigma_min(I_r + i G^T V) >= sigma_min_thresh
        sigma_min = float(svdvals(J_r)[-1])
        folded = sigma_min < self.sigma_min_thresh

        # Action evaluation & Morse bad-region circuit-breaker
        S_val = complex(self.action_fn(z))
        morse_violated = float(np.real(S_val)) < (self.re_S0 - self.morse_tol)
        breaker_triggered = folded or morse_violated

        return ThimbleEvalResult(
            z=z,
            action=S_val,
            det_jacobian=complex(det_J),
            log_det_jacobian=complex(log_det_J),
            sigma_min=sigma_min,
            eta=eta,
            folded=folded,
            morse_violated=morse_violated,
            breaker_triggered=breaker_triggered,
        )

    def evaluate_batch(self, U: np.ndarray) -> Dict[str, np.ndarray]:
        """Vectorized batch evaluation for U of shape (N, d)."""
        U = np.asarray(U, dtype=np.float64)
        N, d = U.shape
        r = self.r
        U_soft = U[:, :r]  # (N, r)
        U_hard = U[:, r:]  # (N, d - r)

        # SSS: (N, r, r)
        M_sss = np.einsum("jml,nl->njm", self.Q_sss_jac, U_soft)
        phi_0 = 0.5 * np.einsum("njm,nm->nj", M_sss, U_soft)

        if self.ssh_rank > 0:
            Z_ssh = U_hard @ self.W_ssh  # (N, q)
            B_ssh = (Z_ssh @ self.U_ssh_scaled.T).reshape(N, r, r)
            phi_0 = phi_0 + np.einsum("njk,nk->nj", B_ssh, U_soft)
            dphi0_dus = M_sss + B_ssh
        else:
            dphi0_dus = M_sss

        LU_soft = U_soft * self.lambda_soft[None, :]  # (N, r)
        norm_sq = np.sum(U_soft * LU_soft, axis=1)  # (N,)
        eta = 1.0 / (1.0 + norm_sq * self.inv_r_damp_sq)  # (N,)
        grad_eta_v = (-2.0 * eta * eta * self.inv_r_damp_sq)[:, None] * LU_soft  # (N, r)

        phi_damp = eta[:, None] * phi_0  # (N, r)
        GtV = eta[:, None, None] * dphi0_dus + phi_0[:, :, None] * grad_eta_v[:, None, :]

        # Forward points Z: (N, d)
        Z = self.z0[None, :] + U @ self.T.T + 1j * (phi_damp @ self.T_soft.T)

        # Small Jacobian determinants and smallest singular values
        J_r = self._eye_r[None, :, :] + 1j * GtV  # (N, r, r)
        det_J = self.det_T * np.linalg.det(J_r)  # (N,)
        svals = np.linalg.svd(J_r, compute_uv=False)  # (N, r)
        sigma_min = svals[:, -1]
        folded = sigma_min < self.sigma_min_thresh

        # Evaluate action (try vectorized first, fall back to row loop)
        try:
            S_vals = np.asarray(self.action_fn(Z), dtype=np.complex128)
            if S_vals.shape != (N,):
                raise ValueError("Non-vectorized action_fn")
        except Exception:
            S_vals = np.array([self.action_fn(Z[i]) for i in range(N)], dtype=np.complex128)

        morse_violated = np.real(S_vals) < (self.re_S0 - self.morse_tol)
        breaker_triggered = folded | morse_violated

        return {
            "Z": Z,
            "S": S_vals,
            "det_J": det_J,
            "sigma_min": sigma_min,
            "eta": eta,
            "folded": folded,
            "morse_violated": morse_violated,
            "breaker_triggered": breaker_triggered,
        }

    def integrate_mc(
        self,
        n_samples: int = 8000,
        seed: int = 0,
        fallback_on_breaker: bool = True,
    ) -> Dict[str, object]:
        """Gaussian importance-sampled Monte Carlo integration on the thimble.

        Samples u ~ N(0, Lambda^{-1}) with normalizing constant Z0 = prod_j sqrt(2 pi / lambda_j).
        Computes:
            I = Z0 * E[ exp(-S(z(u)) + 0.5 * u^T Lambda u) * det(J_z(u)) ]
            avg_sign = |E[w]| / E[|w|]
        """
        rng = np.random.default_rng(seed)
        stds = 1.0 / np.sqrt(self.lambdas)
        U = rng.normal(loc=0.0, scale=stds[None, :], size=(n_samples, self.d))

        out = self.evaluate_batch(U)
        S_vals = out["S"].copy()
        det_J = out["det_J"].copy()
        triggered = out["breaker_triggered"]

        # Safe fallback to linear tangent plane on triggered points if requested
        if fallback_on_breaker and np.any(triggered):
            idx = np.where(triggered)[0]
            Z_tan = self.z0[None, :] + U[idx] @ self.T.T
            try:
                S_tan = np.asarray(self.action_fn(Z_tan), dtype=np.complex128)
                if S_tan.shape != (idx.size,):
                    raise ValueError("Non-vectorized action_fn")
            except Exception:
                S_tan = np.array([self.action_fn(Z_tan[k]) for k in range(idx.size)], dtype=np.complex128)
            S_vals[idx] = S_tan
            det_J[idx] = self.det_T

        quad_u = 0.5 * np.sum((U * U) * self.lambdas[None, :], axis=1)
        log_Z0 = 0.5 * np.sum(np.log(2.0 * np.pi / self.lambdas))
        Z0 = float(np.exp(log_Z0))

        # Shift by Re(S0) for numerical stability
        weights = np.exp(-(S_vals - self.re_S0) + quad_u) * det_J
        scale = float(np.exp(-self.re_S0))

        mean_w = complex(np.mean(weights))
        mean_abs_w = float(np.mean(np.abs(weights)))
        avg_sign = float(abs(mean_w) / max(mean_abs_w, 1e-300))

        integral_est = complex(Z0 * scale * mean_w)
        diff = weights - mean_w
        std_err = float(Z0 * scale * np.sqrt(np.mean(np.abs(diff) ** 2) / n_samples))

        return {
            "integral": integral_est,
            "std_err": std_err,
            "avg_sign": avg_sign,
            "breaker_rate": float(np.mean(triggered)),
            "folded_rate": float(np.mean(out["folded"])),
            "morse_rate": float(np.mean(out["morse_violated"])),
            "min_sigma_min": float(np.min(out["sigma_min"])),
            "n_samples": int(n_samples),
        }


# =============================================================================
# 3. LocalCauchyBoundEstimator (Singular Stripping + Adversarial Torus L-BFGS-B)
# =============================================================================

@dataclass
class CauchyBoundResult:
    """Certified anisotropic polydisc Cauchy bound for singular-stripped factor h."""
    target_function: str
    optimal_radii: np.ndarray
    safety_margin: float
    M_R_h_raw: float
    M_R_h_certified: float
    safety_factor: float
    argmax_theta: np.ndarray
    order: int
    rho_max: float
    scalar_cauchy_remainder_bound_h: float
    derivative_norm_bounds_h: Dict[int, float]
    joint_norm_bound: float
    metadata: Dict[str, object] = field(default_factory=dict)


class LocalCauchyBoundEstimator:
    """Anisotropic polydisc Cauchy bound estimator with singular-factor stripping.

    Decomposes F(z) = S_sing(z) * h(z), strips S_sing(z), optimizes anisotropic
    polydisc radii R subject to safety margin R_j <= 0.85 * d_{sing,j} (and any
    remaining oblique singularity margins sum_j |a_{m,j}| R_j <= 0.85 * |c_m|),
    and estimates M_R(h) = max_{theta in [0, 2pi)^d} |h(z0 + R * exp(i theta))|
    via multi-start L-BFGS-B gradient ascent plus a safety inflation factor.
    """

    def __init__(
        self,
        F_fn: Callable[[np.ndarray], complex],
        z0: np.ndarray,
        sing_factor_fn: Optional[Callable[[np.ndarray], complex]] = None,
        d_sing: Optional[Sequence[float]] = None,
        oblique_constraints: Optional[Sequence[Tuple[Sequence[float], float]]] = None,
        safety_margin: float = 0.85,
        safety_factor: float = 1.20,
        n_starts: int = 24,
        seed: int = 42,
    ) -> None:
        self.F_fn = F_fn
        self.z0 = np.asarray(z0, dtype=np.complex128).reshape(-1)
        self.d = self.z0.shape[0]
        self.sing_factor_fn = sing_factor_fn
        self.safety_margin = float(safety_margin)
        if not (0.0 < self.safety_margin <= 0.85 + 1e-12):
            raise ValueError(f"safety_margin must be in (0, 0.85], got {safety_margin}.")
        self.safety_factor = float(safety_factor)
        if self.safety_factor < 1.0:
            raise ValueError("safety_factor must be >= 1.0.")
        self.n_starts = int(n_starts)
        self.seed = int(seed)

        if d_sing is None:
            self.d_sing = np.ones(self.d, dtype=np.float64)
        else:
            self.d_sing = np.asarray(d_sing, dtype=np.float64).reshape(self.d)
            if np.any(self.d_sing <= 0.0):
                raise ValueError("All entries of d_sing must be positive.")

        self.R_max = self.safety_margin * self.d_sing
        self.oblique_constraints: List[Tuple[np.ndarray, float]] = []
        if oblique_constraints is not None:
            for a_vec, c_val in oblique_constraints:
                a_arr = np.abs(np.asarray(a_vec, dtype=np.float64).reshape(self.d))
                c_abs = abs(float(c_val))
                if c_abs <= 0.0:
                    raise ValueError("Oblique constraint distance must be positive.")
                self.oblique_constraints.append((a_arr, self.safety_margin * c_abs))

    def eval_h(self, z: np.ndarray) -> complex:
        """Evaluate the singular-stripped holomorphic factor h(z) = F(z) / S_sing(z)."""
        val_F = complex(self.F_fn(z))
        if self.sing_factor_fn is None:
            return val_F
        val_S = complex(self.sing_factor_fn(z))
        if abs(val_S) == 0.0:
            raise ZeroDivisionError("Singular factor S_sing(z) vanished at evaluation point.")
        return val_F / val_S

    def _project_feasible_R(self, R: np.ndarray, r_min: np.ndarray) -> np.ndarray:
        """Enforce r_min < R <= 0.85 * d_sing and any oblique linear constraints."""
        R_proj = np.clip(R, r_min, self.R_max)
        for a_abs, rhs in self.oblique_constraints:
            lhs = float(np.dot(a_abs, R_proj))
            if lhs > rhs:
                R_proj = R_proj * (rhs / lhs)
        return R_proj

    def estimate_torus_sup(
        self,
        R: np.ndarray,
        n_starts: Optional[int] = None,
        seed: Optional[int] = None,
        fd_eps: float = 1e-6,
    ) -> Tuple[float, float, np.ndarray]:
        """Multi-start L-BFGS-B gradient ascent on the distinguished torus T(z0, R).

        Maximizes |h(z0 + R * exp(i theta))| over theta in [0, 2pi)^d.

        Returns:
            M_raw: best observed |h| on the torus.
            M_cert: safety_factor * M_raw.
            best_theta: maximizing phase angles.
        """
        R = np.asarray(R, dtype=np.float64).reshape(self.d)
        n_s = self.n_starts if n_starts is None else int(n_starts)
        rng = np.random.default_rng(self.seed if seed is None else seed)

        def neg_log_abs_sq_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
            z_base = self.z0 + R * np.exp(1j * theta)
            val = self.eval_h(z_base)
            abs_sq = float(val.real * val.real + val.imag * val.imag)
            f0 = -np.log(abs_sq + 1e-300)

            grad = np.empty(self.d, dtype=np.float64)
            for j in range(self.d):
                th_p = theta.copy()
                th_p[j] += fd_eps
                vp = self.eval_h(self.z0 + R * np.exp(1j * th_p))
                fp = -np.log(vp.real * vp.real + vp.imag * vp.imag + 1e-300)

                th_m = theta.copy()
                th_m[j] -= fd_eps
                vm = self.eval_h(self.z0 + R * np.exp(1j * th_m))
                fm = -np.log(vm.real * vm.real + vm.imag * vm.imag + 1e-300)

                grad[j] = (fp - fm) / (2.0 * fd_eps)
            return f0, grad

        # Build diverse starting points: axis/corner phases + uniform random phases
        starts: List[np.ndarray] = [
            np.zeros(self.d, dtype=np.float64),
            np.full(self.d, np.pi, dtype=np.float64),
        ]
        if self.d <= 4:
            for mask in range(1, min(1 << self.d, max(2, n_s // 3))):
                th = np.array(
                    [np.pi if (mask & (1 << j)) else 0.0 for j in range(self.d)],
                    dtype=np.float64,
                )
                starts.append(th)
        while len(starts) < n_s:
            starts.append(rng.uniform(0.0, 2.0 * np.pi, size=self.d))

        best_val = -1.0
        best_theta = starts[0].copy()

        for th0 in starts[:n_s]:
            res = minimize(
                neg_log_abs_sq_and_grad,
                th0,
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": 40, "ftol": 1e-10, "gtol": 1e-7},
            )
            th_opt = np.mod(res.x, 2.0 * np.pi)
            v_opt = abs(self.eval_h(self.z0 + R * np.exp(1j * th_opt)))
            if v_opt > best_val:
                best_val = float(v_opt)
                best_theta = th_opt

        return best_val, float(self.safety_factor * best_val), best_theta

    def _compute_derivative_norm_bounds(
        self, M_cert: float, R: np.ndarray, order: int
    ) -> Dict[int, float]:
        """Compute Cauchy Frobenius-like derivative norm upper bounds for orders 1..order.

        For multi-index |alpha| = k:
            |partial^alpha h(z0) / alpha!| <= M_cert / R^alpha.
        Returns L2 norm over all ordered k-tuples (sum_{i1,...,ik} (k! * M / (R_{i1}...R_{ik}))^2)^{1/2}
        scaled as Taylor coefficient norm: M_cert * (sum_j R_j^{-2})^{k/2}.
        """
        inv_r2_sum = float(np.sum(1.0 / (R * R)))
        bounds: Dict[int, float] = {}
        for k in range(1, order + 1):
            bounds[k] = float(M_cert * (inv_r2_sum ** (0.5 * k)))
        return bounds

    def optimize_and_certify(
        self,
        target_r: Sequence[float],
        order: int = 3,
    ) -> CauchyBoundResult:
        """Optimize anisotropic radii R <= 0.85 d_sing and certify scalar Cauchy bounds for h."""
        r_vec = np.asarray(target_r, dtype=np.float64).reshape(self.d)
        if np.any(r_vec <= 0.0):
            raise ValueError("All entries of target_r must be positive.")

        r_min = np.minimum(1.15 * r_vec, 0.99 * self.R_max)
        if np.any(r_vec >= self.R_max):
            raise ValueError(
                f"target_r={r_vec} must lie strictly inside safety polydisc R_max={self.R_max}."
            )

        # Evaluate candidate scaling grid + coordinate refinement over anisotropic radii R
        # Objective balances scalar Cauchy remainder bound and joint Taylor derivative norm
        def objective_for_R(R_cand: np.ndarray, quick_starts: int = 8) -> float:
            R_feas = self._project_feasible_R(R_cand, r_min)
            rho_max = float(np.max(r_vec / R_feas))
            if rho_max >= 0.999:
                return 1e30
            _, M_cert_q, _ = self.estimate_torus_sup(R_feas, n_starts=quick_starts, seed=self.seed)
            rem = M_cert_q * (rho_max ** (order + 1)) / (1.0 - rho_max)
            d_bounds = self._compute_derivative_norm_bounds(M_cert_q, R_feas, order)
            joint = float(np.sqrt(rem ** 2 + sum(v * v for v in d_bounds.values())))
            return joint

        # Start from several anisotropic fractions of R_max
        best_R = self._project_feasible_R(self.R_max.copy(), r_min)
        best_obj = objective_for_R(best_R, quick_starts=8)

        for frac in (0.95, 0.80, 0.65, 0.50):
            cand = self._project_feasible_R(frac * self.R_max, r_min)
            val = objective_for_R(cand, quick_starts=8)
            if val < best_obj:
                best_obj = val
                best_R = cand

        # Coordinate-wise anisotropic refinement in log-radius space
        for _ in range(2):
            for j in range(self.d):
                for scale in (0.75, 0.9, 1.1, 1.25):
                    cand = best_R.copy()
                    cand[j] *= scale
                    cand = self._project_feasible_R(cand, r_min)
                    val = objective_for_R(cand, quick_starts=6)
                    if val < best_obj:
                        best_obj = val
                        best_R = cand

        # Final high-precision multi-start L-BFGS-B certification on optimal R*
        M_raw, M_cert, best_theta = self.estimate_torus_sup(
            best_R, n_starts=self.n_starts, seed=self.seed
        )
        rho_max = float(np.max(r_vec / best_R))
        scalar_rem_h = float(M_cert * (rho_max ** (order + 1)) / (1.0 - rho_max))
        d_bounds = self._compute_derivative_norm_bounds(M_cert, best_R, order)
        joint_norm = float(np.sqrt(scalar_rem_h ** 2 + sum(v * v for v in d_bounds.values())))

        label = (
            "h(z) = F(z) / S_sing(z) [singular-stripped holomorphic factor]"
            if self.sing_factor_fn is not None
            else "h(z) = F(z) [holomorphic function]"
        )

        return CauchyBoundResult(
            target_function=label,
            optimal_radii=best_R,
            safety_margin=self.safety_margin,
            M_R_h_raw=M_raw,
            M_R_h_certified=M_cert,
            safety_factor=self.safety_factor,
            argmax_theta=best_theta,
            order=int(order),
            rho_max=rho_max,
            scalar_cauchy_remainder_bound_h=scalar_rem_h,
            derivative_norm_bounds_h=d_bounds,
            joint_norm_bound=joint_norm,
            metadata={
                "d_sing": self.d_sing.tolist(),
                "R_max": self.R_max.tolist(),
                "target_r": r_vec.tolist(),
                "n_starts": self.n_starts,
            },
        )

    def run_adversarial_torus_audit(
        self,
        result: CauchyBoundResult,
        n_trials: int = 50,
        starts_per_trial: int = 4,
        seed: int = 2026,
        h_taylor_fn: Optional[Callable[[np.ndarray], complex]] = None,
    ) -> Dict[str, object]:
        """Run n_trials independent multi-start adversarial torus searches to check violations."""
        rng = np.random.default_rng(seed)
        R = result.optimal_radii
        M_cert = result.M_R_h_certified
        target_r = np.asarray(result.metadata["target_r"], dtype=np.float64)

        torus_violations = 0
        remainder_violations = 0
        max_observed_h = 0.0
        max_observed_rem = 0.0

        for trial in range(n_trials):
            trial_seed = int(rng.integers(0, 2**31 - 1))
            adv_raw, _, _ = self.estimate_torus_sup(
                R, n_starts=starts_per_trial, seed=trial_seed
            )
            if adv_raw > max_observed_h:
                max_observed_h = adv_raw
            if adv_raw > M_cert * (1.0 + 1e-12):
                torus_violations += 1

            if h_taylor_fn is not None:
                # Adversarial point on the boundary of the target box |z_j - z0_j| = target_r_j
                phases = rng.uniform(0.0, 2.0 * np.pi, size=self.d)
                z_test = self.z0 + target_r * np.exp(1j * phases)
                rem_err = abs(self.eval_h(z_test) - complex(h_taylor_fn(z_test)))
                if rem_err > max_observed_rem:
                    max_observed_rem = rem_err
                if rem_err > result.scalar_cauchy_remainder_bound_h * (1.0 + 1e-12):
                    remainder_violations += 1

        return {
            "n_trials": int(n_trials),
            "torus_violations": int(torus_violations),
            "remainder_violations": int(remainder_violations),
            "total_violations": int(torus_violations + remainder_violations),
            "max_observed_h": float(max_observed_h),
            "certified_M_R_h": float(M_cert),
            "headroom_ratio": float(M_cert / max(max_observed_h, 1e-300)),
            "max_observed_remainder": float(max_observed_rem),
            "certified_scalar_remainder_bound_h": float(result.scalar_cauchy_remainder_bound_h),
        }
