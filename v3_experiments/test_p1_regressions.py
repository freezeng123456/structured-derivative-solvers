"""
Standalone regression suite for P1-1 (complex underflow unitary rotation),
P1-2 (1D Hermite rescaling & explicit overflow diagnostics), and
P1-3 (diagonal residual inclusion & dense indefinite truncation).
"""
import math
import numpy as np
import mpmath as mp

from improved_algo import (
    adaptive_rank_hs_solver,
    hermite_exact_deriv_general,
    signed_lowrank_hs_solver,
)

mp.mp.dps = 60


def mp_exact_rank1_uniform(
    n: int, a_val: int, b_val: float, d_val: float, w_val: float, sign_val: float
):
    """Exact 60-digit mpmath reference for uniform rank-1 K = diag(d) + sign * w w^T."""
    def poly_mul(p, q):
        out = [mp.mpf(0)] * (len(p) + len(q) - 1)
        for i, pi in enumerate(p):
            if pi == 0:
                continue
            for j, qj in enumerate(q):
                out[i + j] += pi * qj
        return out

    b_m = mp.mpf(b_val)
    d_m = mp.mpf(d_val)
    c_m = mp.mpf(w_val) if sign_val > 0 else mp.mpc(0, w_val)

    h0 = [mp.mpf(1)]
    h1 = [b_m, c_m]
    for k in range(2, a_val + 1):
        t1 = poly_mul([b_m, c_m], h1)
        t2 = [(k - 1) * d_m * x for x in h0]
        h2 = [t1[i] + (t2[i] if i < len(t2) else 0) for i in range(len(t1))]
        h0, h1 = h1, h2

    prod = [mp.mpf(1)]
    for _ in range(n):
        prod = poly_mul(prod, h1)

    total = mp.mpc(0)
    dbl_fact = mp.mpf(1)
    for k in range(0, len(prod), 2):
        if k > 0:
            dbl_fact *= (k - 1)
        total += prod[k] * dbl_fact

    val = mp.re(total)
    sgn = 1 if val > 0 else (-1 if val < 0 else 0)
    log_abs = float(mp.log(abs(val))) if sgn != 0 else -math.inf
    return sgn, log_abs


def test_p1_1_complex_underflow():
    print("=== P1-1: Complex Underflow Unitary Rotation ===")
    for label, scale in [
        ("C1 (1e-85)", 1e-85),
        ("C1b (1e-100)", 1e-100),
        ("C1c (1e-150)", 1e-150),
    ]:
        n = 4
        alpha = [1] * n
        b = [scale] * n
        d = [0.0] * n
        W = np.array([[scale] * n], dtype=np.float64)
        signs = [-1.0]
        true_sgn, true_log = mp_exact_rank1_uniform(n, 1, scale, 0.0, scale, -1.0)
        for backend in ("numpy", "cpp"):
            res = signed_lowrank_hs_solver(alpha, b, d, W, signs, backend=backend)
            if res.sign == true_sgn:
                rel_err = abs(math.expm1(res.log_abs - true_log))
            else:
                rel_err = 1.0 + math.exp(res.log_abs - true_log)
            cert = res.details["error_certificate"]
            print(
                f"  {label} [{backend:5s}]: sgn={res.sign} (true={true_sgn}), "
                f"rel_err={rel_err:.3e}, certified={cert['certified']}"
            )
            assert res.sign == true_sgn, f"{label} {backend} sign mismatch"
            assert rel_err < 1e-12, f"{label} {backend} rel_err={rel_err}"


def test_p1_2_hermite_overflow():
    print("\n=== P1-2A: Rescalable Extreme Hermite (Probe C2, log|D|~3315.7) ===")
    n = 4
    alpha = [40] * n
    b = [1e9] * n
    d = [0.5] * n
    W = np.array([[0.1] * n], dtype=np.float64)
    for path_name, signs in [("Real (+1)", [1.0]), ("Complex (-1)", [-1.0])]:
        true_sgn, true_log = mp_exact_rank1_uniform(n, 40, 1e9, 0.5, 0.1, signs[0])
        for backend in ("numpy", "cpp"):
            res = signed_lowrank_hs_solver(alpha, b, d, W, signs, backend=backend)
            rel_err = (
                abs(math.expm1(res.log_abs - true_log))
                if res.sign == true_sgn
                else math.inf
            )
            cert = res.details["error_certificate"]
            print(
                f"  C2 {path_name} [{backend:5s}]: sgn={res.sign}, "
                f"log_abs={res.log_abs:.4f} (true={true_log:.4f}), "
                f"rel_err={rel_err:.3e}, ovf={cert['overflow_nodes']}, "
                f"certified={cert['certified']}"
            )
            assert res.sign == true_sgn
            assert rel_err < 1e-11
            assert cert["overflow_nodes"] == 0
            assert cert["certified"] is True

    res_r0 = signed_lowrank_hs_solver(
        [40] * 4, [1e9] * 4, [0.5] * 4, np.zeros((0, 4)), [], backend="numpy"
    )
    true_sgn0, true_log0 = mp_exact_rank1_uniform(4, 40, 1e9, 0.5, 0.0, 1.0)
    rel_err0 = abs(math.expm1(res_r0.log_abs - true_log0))
    print(
        f"  C2 Rank-0 [numpy]: sgn={res_r0.sign}, log_abs={res_r0.log_abs:.4f}, "
        f"rel_err={rel_err0:.3e}, certified={res_r0.details['error_certificate']['certified']}"
    )
    assert res_r0.sign == true_sgn0 and rel_err0 < 1e-11

    print("\n=== P1-2B: Unrecoverable Overflow -> certified=False & Diagnostics ===")
    for path_name, signs in [("Real (+1)", [1.0]), ("Complex (-1)", [-1.0])]:
        for backend in ("numpy", "cpp"):
            res = signed_lowrank_hs_solver(
                [4, 4, 4, 4],
                [1e308] * 4,
                [1e308] * 4,
                np.array([[1e307] * 4]),
                signs,
                backend=backend,
            )
            cert = res.details["error_certificate"]
            print(
                f"  Full-ovf {path_name} [{backend:5s}]: ovf={cert['overflow_nodes']}, "
                f"hermite_ovf={res.details['hermite_overflow']}, "
                f"certified={cert['certified']}"
            )
            assert cert["overflow_nodes"] > 0
            assert res.details["hermite_overflow"] is True
            assert cert["certified"] is False
            assert not math.isfinite(cert["total_err_bound"])

    for path_name, signs in [("Real (+1)", [1.0]), ("Complex (-1)", [-1.0])]:
        for backend in ("numpy", "cpp"):
            res = signed_lowrank_hs_solver(
                [2, 2],
                [1e308, 1e308],
                [0.0, 0.0],
                np.array([[1e308, 1e308]]),
                signs,
                backend=backend,
            )
            cert = res.details["error_certificate"]
            print(
                f"  Partial-ovf {path_name} [{backend:5s}]: ovf={cert['overflow_nodes']}, "
                f"hermite_ovf={res.details['hermite_overflow']}, "
                f"certified={cert['certified']}"
            )
            assert cert["overflow_nodes"] > 0
            assert res.details["hermite_overflow"] is True
            assert cert["certified"] is False

    res_r0_ovf = signed_lowrank_hs_solver(
        [4, 4], [1e308, 1e308], [1e308, 1e308], np.zeros((0, 2)), []
    )
    print(
        f"  Full-ovf Rank-0: ovf={res_r0_ovf.details['overflow_nodes']}, "
        f"certified={res_r0_ovf.details['error_certificate']['certified']}"
    )
    assert res_r0_ovf.details["overflow_nodes"] > 0
    assert res_r0_ovf.details["error_certificate"]["certified"] is False


def test_p1_3_rank_trunc_and_dense():
    print("\n=== P1-3: Diagonal Residual Inclusion & Dense Indefinite Truncation ===")
    E_diag = np.diag([0.1, 0.1, 0.1, 0.1])
    res_diag = signed_lowrank_hs_solver(
        [2] * 4,
        [1.0] * 4,
        [0.5] * 4,
        np.array([[0.2] * 4]),
        [1.0],
        residual_matrix=E_diag,
        backend="cpp",
    )
    rt_bound = res_diag.details["error_certificate"]["rank_trunc_err_bound"]
    print(f"  Diagonal residual E=0.1*I -> rank_trunc_err_bound={rt_bound:.4e}")
    assert rt_bound > 0.0

    rng = np.random.default_rng(20261215)
    covered = 0
    for t in range(15):
        A = rng.normal(0, 0.4, size=(6, 6))
        K = 0.5 * (A + A.T)
        b_t = rng.normal(0, 1.0, size=6)
        alpha_t = [3] * 6
        exact_val = hermite_exact_deriv_general(alpha_t, b_t, K)
        res_t = adaptive_rank_hs_solver(alpha_t, b_t, K, max_rank=2, backend="cpp")
        cert_t = res_t.details["error_certificate"]
        rel_err_t = abs(res_t.value - exact_val) / max(abs(exact_val), 1e-300)
        if cert_t["total_err_bound"] >= rel_err_t:
            covered += 1
        assert cert_t["certified"] is False, f"Dense trial {t} certified=True"
    print(f"  Dense indefinite 15-trial C3 check: covered={covered}/15, all certified=False")
    assert covered == 15


if __name__ == "__main__":
    test_p1_1_complex_underflow()
    test_p1_2_hermite_overflow()
    test_p1_3_rank_trunc_and_dense()
    print("\nALL P1 REGRESSION TESTS PASSED!")
