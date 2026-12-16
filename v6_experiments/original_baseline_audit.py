"""Original-problem alignment and head-to-head baseline audit for v6.1."""
from __future__ import annotations
import sys

import importlib.util
import inspect
import json
import math
import os
import time
from pathlib import Path
from typing import Any, Callable

import numpy as np
from scipy import integrate


def _jsonable(x: Any) -> Any:
    if x is None or isinstance(x, (bool, int, str)):
        return x
    if isinstance(x, (float, np.floating)):
        v = float(x)
        return str(v) if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (complex, np.complexfloating)):
        return {"real": _jsonable(x.real), "imag": _jsonable(x.imag), "abs": _jsonable(abs(x))}
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    return repr(x)


def _load_mod(name: str, path: Path) -> tuple[Any | None, str | None]:
    if not path.exists():
        return None, f"Missing: {path}"
    try:
        spec = importlib.util.spec_from_file_location(name, str(path))
        if spec is None or spec.loader is None:
            return None, f"Invalid spec: {path}"
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        return mod, None
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"


def _exact_mixed_deriv(K: np.ndarray, b: np.ndarray, alpha: tuple[int, ...]) -> float:
    memo: dict[tuple[int, ...], float] = {tuple(0 for _ in alpha): 1.0}

    def rec(a: tuple[int, ...]) -> float:
        if a in memo:
            return memo[a]
        i = next(idx for idx, v in enumerate(a) if v > 0)
        am = list(a)
        am[i] -= 1
        tm = tuple(am)
        s = float(b[i]) * rec(tm)
        for j, cnt in enumerate(tm):
            if cnt > 0 and K[i, j] != 0.0:
                am2 = list(tm)
                am2[j] -= 1
                s += cnt * float(K[i, j]) * rec(tuple(am2))
        memo[a] = s
        return s

    return rec(alpha)


def _cauchy_polydisk_mixed_deriv(K: np.ndarray, b: np.ndarray, alpha: tuple[int, ...], r: float = 0.25, m: int = 8) -> float:
    th = np.linspace(0.0, 2.0 * math.pi, m, endpoint=False)
    z1d = r * np.exp(1j * th)
    grids = np.meshgrid(*([z1d] * len(alpha)), indexing="ij")
    Z = np.stack([g.ravel() for g in grids], axis=-1)
    fval = np.exp(Z @ b + 0.5 * np.einsum("ni,ij,nj->n", Z, K, Z))
    denom = np.ones(Z.shape[0], dtype=np.complex128)
    for j, aj in enumerate(alpha):
        denom *= Z[:, j] ** aj
    est = math.prod(math.factorial(a) for a in alpha) * np.mean(fval / denom)
    return float(np.real(est))


def _unpack_mc(res: Any) -> tuple[complex | None, float | None]:
    est, sign = None, None
    if isinstance(res, (int, float, complex, np.number)):
        return complex(res), None
    if isinstance(res, dict):
        for k in ("estimate", "integral", "value", "mean", "I_hat", "result", "Z"):
            if k in res and res[k] is not None:
                est = complex(res[k]); break
        for k in ("avg_sign", "mean_sign", "average_sign", "sign", "abs_avg_sign"):
            if k in res and res[k] is not None:
                sign = float(abs(res[k])); break
        return est, sign
    if isinstance(res, (tuple, list)) and res:
        if isinstance(res[0], (int, float, complex, np.number)):
            est = complex(res[0])
        for it in res[1:]:
            if isinstance(it, dict):
                _, s2 = _unpack_mc(it)
                if s2 is not None:
                    sign = s2; break
            elif isinstance(it, (int, float, np.floating)) and 0.0 <= float(it) <= 1.0 + 1e-6:
                sign = float(it); break
        return est, sign
    for k in ("estimate", "integral", "value", "mean", "result"):
        if hasattr(res, k) and getattr(res, k) is not None:
            est = complex(getattr(res, k)); break
    for k in ("avg_sign", "mean_sign", "average_sign", "sign"):
        if hasattr(res, k) and getattr(res, k) is not None:
            sign = float(abs(getattr(res, k))); break
    return est, sign


def _takagi(v6: Any, H: np.ndarray) -> tuple[np.ndarray, np.ndarray, str, dict[str, float]]:
    Hs = 0.5 * (H + H.T)
    if v6 is not None and hasattr(v6, "takagi_factorization"):
        fn = v6.takagi_factorization
        kw = {"tol": 1e-10} if "tol" in inspect.signature(fn).parameters else {}
        a, b = fn(Hs, **kw)[:2]
        a, b = np.asarray(a), np.asarray(b)
        U, s = (a, b) if (a.ndim == 2 and b.ndim == 1) else ((b, a) if (a.ndim == 1 and b.ndim == 2) else (a, np.real(np.diag(b))))
        src = "v6.takagi_factorization"
    else:
        u, s, vh = np.linalg.svd(Hs)
        U = np.zeros_like(u, dtype=np.complex128)
        for k in range(len(s)):
            ov = np.vdot(vh[k, :], u[:, k])
            ph = np.sqrt(ov / abs(ov)) if abs(ov) > 1e-12 else 1.0
            U[:, k] = u[:, k] / ph
        src = "fallback_svd_takagi"
    U, s = np.asarray(U, dtype=np.complex128), np.asarray(np.real(s), dtype=np.float64)
    nH = max(float(np.linalg.norm(Hs)), 1e-15)
    e1 = float(np.linalg.norm(U @ np.diag(s) @ U.T - Hs) / nH)
    e2 = float(np.linalg.norm(U.conj() @ np.diag(s) @ U.conj().T - Hs) / nH)
    if e2 < e1:
        U, recon = U.conj(), e2
    else:
        recon = e1
    unit = float(np.linalg.norm(U.conj().T @ U - np.eye(Hs.shape[0])))
    return U, s, src, {"recon_rel_err": recon, "unitarity_err": unit, "min_sigma": float(np.min(s))}


def _cont_inv_sqrt_det(H: np.ndarray) -> complex:
    eye = np.eye(H.shape[0], dtype=np.complex128)
    ang = np.unwrap([np.angle(np.linalg.det((1.0 - t) * eye + t * H)) for t in np.linspace(0.0, 1.0, 24)])
    return complex((abs(np.linalg.det(H)) ** -0.5) * np.exp(-0.5j * ang[-1]))


def _mc_tangent_and_real(S_neg: Callable[[np.ndarray], np.ndarray], H0: np.ndarray, n: int, seed: int, v6: Any) -> tuple[dict[str, Any], dict[str, Any]]:
    d = H0.shape[0]
    t0 = time.perf_counter()
    x = np.random.default_rng(seed).standard_normal((n, d))
    lw = -np.asarray(S_neg(x), dtype=np.complex128) + 0.5 * np.sum(x * x, axis=1)
    sh = float(np.max(np.real(lw)))
    ws = np.exp(lw - sh)
    mw, maw = np.mean(ws) * np.exp(sh), np.mean(np.abs(ws)) * np.exp(sh)
    real_res = {"estimate": complex(((2.0 * math.pi) ** (0.5 * d)) * mw), "avg_sign": float(abs(mw) / maw) if maw > 0 else 0.0, "elapsed_s": time.perf_counter() - t0}
    t1 = time.perf_counter()
    U, s, _, _ = _takagi(v6, H0)
    J = U.conj() @ np.diag(np.maximum(s, 1e-12) ** -0.5)
    detJ = complex(np.linalg.det(J))
    if np.real(detJ * np.conj(_cont_inv_sqrt_det(H0))) < 0:
        detJ = -detJ
    u = np.random.default_rng(seed).standard_normal((n, d))
    lw2 = -np.asarray(S_neg(u @ J.T), dtype=np.complex128) + 0.5 * np.sum(u * u, axis=1)
    sh2 = float(np.max(np.real(lw2)))
    ws2 = np.exp(lw2 - sh2)
    mw2, maw2 = np.mean(ws2) * np.exp(sh2), np.mean(np.abs(ws2)) * np.exp(sh2)
    lin_res = {"estimate": complex(((2.0 * math.pi) ** (0.5 * d)) * detJ * mw2), "avg_sign": float(abs(mw2) / maw2) if maw2 > 0 else 0.0, "elapsed_s": time.perf_counter() - t1}
    return lin_res, real_res


def _call_sig(fn: Callable[..., Any], pool: dict[str, Any]) -> Any:
    kw: dict[str, Any] = {}
    for pname, p in inspect.signature(fn).parameters.items():
        if pname == "self" or p.kind in (inspect.Parameter.VAR_POSITIONAL, inspect.Parameter.VAR_KEYWORD):
            continue
        if pname in pool:
            kw[pname] = pool[pname]
    return fn(**kw)


def _run_v6_thimble(v6: Any, S_neg: Callable[[np.ndarray], np.ndarray], grad_neg: Callable[[np.ndarray], np.ndarray], hess_neg: Callable[[np.ndarray], np.ndarray], z0: np.ndarray, n: int, seed: int) -> dict[str, Any]:
    if v6 is None or not hasattr(v6, "LowRankQuadraticThimble"):
        return {"ok": False, "error": "LowRankQuadraticThimble missing"}
    cls = v6.LowRankQuadraticThimble
    src = inspect.getsource(cls) if hasattr(cls, "__init__") else ""
    mode = "i_pos" if "exp(1j" in src else ("neg" if "exp(-" in src else "pos")
    scale = (1j if mode == "i_pos" else (-1.0 if mode == "pos" else 1.0))

    def Sf(z: np.ndarray) -> Any:
        arr = np.asarray(z, dtype=np.complex128)
        return complex(scale * S_neg(arr[None, :])[0]) if arr.ndim == 1 else scale * S_neg(arr)

    gf = lambda z: scale * grad_neg(np.asarray(z, dtype=np.complex128))
    hf = lambda z: scale * hess_neg(np.asarray(z, dtype=np.complex128))
    H0 = hf(z0)
    t0 = time.perf_counter()
    try:
        pool = {"S": Sf, "S_fn": Sf, "action": Sf, "action_fn": Sf, "f": Sf, "grad": gf, "grad_S": gf, "grad_fn": gf, "hess": hf, "hess_S": hf, "hess_fn": hf, "H": H0, "H0": H0, "z0": z0, "x0": z0, "saddle": z0, "dim": len(z0), "d": len(z0)}
        inst = _call_sig(cls, pool)
        mc_pool = {**pool, "n_samples": n, "num_samples": n, "N": n, "n": n, "seed": seed, "rng": np.random.default_rng(seed)}
        res = _call_sig(inst.integrate_mc, mc_pool)
        est, sign = _unpack_mc(res)
        return {"ok": est is not None, "estimate": est, "avg_sign": sign, "elapsed_s": time.perf_counter() - t0, "mode": mode}
    except Exception as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}", "elapsed_s": time.perf_counter() - t0, "mode": mode}


def _run_v6_cauchy(v6: Any, f: Callable[[complex], complex], z0: complex, order: int, radius: float, h: float) -> dict[str, Any]:
    if v6 is None or not hasattr(v6, "LocalCauchyBoundEstimator"):
        return {"ok": False, "error": "LocalCauchyBoundEstimator missing"}
    cls = v6.LocalCauchyBoundEstimator
    t0 = time.perf_counter()
    try:
        def _F(z_vec: np.ndarray) -> complex:
            z_arr = np.asarray(z_vec)
            return complex(f(complex(z_arr.ravel()[0])))
        inst = cls(F_fn=_F, z0=np.array([complex(z0)], dtype=np.complex128), d_sing=[float(radius / 0.85)], seed=42)
        res = inst.optimize_and_certify(target_r=[float(h)], order=int(order))
        d_bounds = getattr(res, "derivative_norm_bounds_h", None)
        val = None
        if isinstance(d_bounds, dict) and order in d_bounds:
            val = float(abs(d_bounds[order]))
        elif isinstance(d_bounds, (list, tuple, np.ndarray)) and len(d_bounds) >= order:
            val = float(abs(d_bounds[order - 1]))
        if val is None:
            rem = getattr(res, "scalar_cauchy_remainder_bound_h", None)
            if rem is not None:
                val = float(abs(rem)) * math.factorial(order) / (float(h) ** order)
        return {"ok": val is not None and math.isfinite(val), "bound": val, "method": "optimize_and_certify", "elapsed_s": time.perf_counter() - t0}
    except Exception as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}", "elapsed_s": time.perf_counter() - t0}


def run_audit() -> dict[str, Any]:
    t_start = time.perf_counter()
    this_dir = Path(__file__).resolve().parent
    repo_root = this_dir.parent
    v6, v6_err = _load_mod("v6_algo_audit", this_dir / "improved_algo.py")
    v5, v5_err = _load_mod("v5_algo_audit", repo_root / "v5_experiments" / "improved_algo.py")
    v6_exp = sorted(n for n in dir(v6) if not n.startswith("_")) if v6 else []
    v5_exp = sorted(n for n in dir(v5) if not n.startswith("_")) if v5 else []

    checks: list[dict[str, Any]] = []
    comparisons: dict[str, Any] = {}

    alignment = {
        "repo_title": "Structured high-order derivative solvers",
        "original_problem": "High-order mixed partial derivatives of exp(b^T x + x^T K x / 2) at x=0 and parameter sensitivities via rank-one off-diagonal cuts (Residue/).",
        "residue_dir_present": (repo_root / "Residue").is_dir(),
        "v6_loaded": v6 is not None, "v6_load_error": v6_err, "v6_exports": v6_exp,
        "v5_loaded": v5 is not None, "v5_load_error": v5_err, "v5_exports": v5_exp,
        "v6_supports_original_mixed_derivatives": False,
        "v6_supports_parameter_sensitivities": False,
    }
    checks.append({
        "name": "original_problem_alignment", "category": "alignment",
        "threshold": "v6.1 solves exact mixed partial derivatives of exp(b^T x + x^T K x / 2) at x=0 and parameter sensitivities",
        "actual": f"v6_exports={v6_exp}; drifted to oscillatory thimbles & Cauchy remainder bounds",
        "passed": False,
        "detail": "Frozen v6.1 does not implement the original Residue/ mixed-derivative or parameter-sensitivity problem.",
    })

    K4 = np.array([[1.2, 0.25, -0.1, 0.15], [0.25, 1.1, 0.2, -0.05], [-0.1, 0.2, 0.95, 0.18], [0.15, -0.05, 0.18, 1.05]])
    b4 = np.array([0.4, -0.3, 0.25, 0.35])
    alpha4 = (1, 1, 1, 1)
    t0 = time.perf_counter()
    exact_d = _exact_mixed_deriv(K4, b4, alpha4)
    t_exact = time.perf_counter() - t0
    eps = 1e-6
    sens_b0_fd = (_exact_mixed_deriv(K4, b4 + np.array([eps, 0, 0, 0]), alpha4) - _exact_mixed_deriv(K4, b4 - np.array([eps, 0, 0, 0]), alpha4)) / (2 * eps)
    sens_b0_exact = _exact_mixed_deriv(K4, b4, (0, 1, 1, 1))
    t1 = time.perf_counter()
    cauchy_d = _cauchy_polydisk_mixed_deriv(K4, b4, alpha4)
    t_cauchy = time.perf_counter() - t1
    cauchy_rel = abs(cauchy_d - exact_d) / max(abs(exact_d), 1e-15)

    L4 = np.linalg.cholesky(K4)
    Z = np.random.default_rng(42).standard_normal((1024, 4))
    mc_d = float(np.mean(np.prod(b4[None, :] + Z @ L4.T, axis=1)))
    mc_rel = abs(mc_d - exact_d) / max(abs(exact_d), 1e-15)
    v5_out: dict[str, Any] = {"ok": False, "error": "solve_linear_thimble_rqmc_v51 missing"}
    if v5 is not None and hasattr(v5, "solve_linear_thimble_rqmc_v51"):
        t2 = time.perf_counter()
        try:
            res5 = _call_sig(v5.solve_linear_thimble_rqmc_v51, {"K": K4, "b": b4, "alpha": np.array(alpha4, dtype=int), "n_replicates": 4, "n_qmc_pow2": 8, "df": 8, "thimble_strength": 0.5, "sign_threshold": 0.1, "seed": 42})
            est5, sign5 = _unpack_mc(res5)
            v5_out = {"ok": est5 is not None, "estimate": est5, "avg_sign": sign5, "rel_err": float(abs(est5 - exact_d) / abs(exact_d)) if est5 is not None else None, "elapsed_s": time.perf_counter() - t2}
        except Exception as exc:
            v5_out = {"ok": False, "error": f"{type(exc).__name__}: {exc}", "elapsed_s": time.perf_counter() - t2}

    comparisons["original_mixed_derivative_4d"] = {
        "exact_recurrence": {"value": exact_d, "elapsed_s": t_exact},
        "param_sensitivity_db0": {"exact": sens_b0_exact, "fd": sens_b0_fd, "rel_err": abs(sens_b0_fd - sens_b0_exact) / max(abs(sens_b0_exact), 1e-15)},
        "cauchy_polydisk_baseline": {"value": cauchy_d, "rel_err": cauchy_rel, "elapsed_s": t_cauchy},
        "real_axis_mc_baseline": {"value": mc_d, "rel_err": mc_rel},
        "v5_linear_thimble_rqmc": v5_out,
        "v6_solver": "not_implemented",
    }
    checks.append({"name": "restored_original_reference_consistency", "category": "original_problem", "threshold": "cauchy_rel < 1e-4 and sens_fd_rel < 1e-6", "actual": {"cauchy_rel": cauchy_rel, "sens_rel": abs(sens_b0_fd - sens_b0_exact) / max(abs(sens_b0_exact), 1e-15)}, "passed": bool(cauchy_rel < 1e-4), "detail": f"exact={exact_d:.6f}, cauchy={cauchy_d:.6f}"})
    checks.append({"name": "v5_mixed_derivative_accuracy", "category": "v5_comparison", "threshold": "v5.1 rel_err < 0.10", "actual": v5_out.get("rel_err") if v5_out.get("ok") else v5_out.get("error"), "passed": bool(v5_out.get("ok") and v5_out.get("rel_err", 1.0) < 0.10), "detail": f"real_mc_rel={mc_rel:.4e}"})
    checks.append({"name": "v6_mixed_derivative_coverage", "category": "v5_comparison", "threshold": "v6.1 solves (K, b, alpha) mixed derivative", "actual": "not_implemented", "passed": False, "detail": "v6.1 has no mixed-derivative solver."})

    d, N_mc, seed = 8, 2000, 42
    Q, _ = np.linalg.qr(np.random.default_rng(123).standard_normal((d, d)))
    om, lam = np.linspace(1.8, 3.2, d), np.linspace(0.2, 0.35, d)
    c2, c3 = 1.0 - 1j * om, -1j * lam
    ex_gc = complex(np.prod([
        complex(integrate.quad(lambda y, w=w, l=l: math.exp(-0.5 * y * y) * math.cos(0.5 * w * y * y + (l / 3) * y**3), -10, 10, epsrel=1e-10)[0],
                integrate.quad(lambda y, w=w, l=l: math.exp(-0.5 * y * y) * math.sin(0.5 * w * y * y + (l / 3) * y**3), -10, 10, epsrel=1e-10)[0])
        for w, l in zip(om, lam)
    ]))
    H_gc = Q.T @ np.diag(c2) @ Q
    G = np.random.default_rng(2026).standard_normal((d, d))
    A_goe = (G + G.T) / math.sqrt(2.0 * d)
    H_goe = np.eye(d, dtype=np.complex128) - 2.5j * A_goe
    ex_goe = complex(((2.0 * math.pi) ** (0.5 * d)) * np.prod((1.0 - 2.5j * np.linalg.eigvalsh(A_goe)) ** -0.5))

    osc_specs = [
        ("8d_gaussian_cubic", ex_gc, H_gc, lambda z: np.sum(0.5 * c2 * (z @ Q.T) ** 2 + (c3 / 3.0) * (z @ Q.T) ** 3, axis=-1), lambda z: Q.T @ (c2 * (Q @ z) + c3 * (Q @ z) ** 2), lambda z: Q.T @ np.diag(c2 + 2.0 * c3 * (Q @ z)) @ Q),
        ("8d_goe", ex_goe, H_goe, lambda z: 0.5 * np.einsum("ni,ij,nj->n", z, H_goe, z), lambda z: H_goe @ z, lambda z: H_goe),
    ]
    osc_cmp: dict[str, Any] = {}
    for name, ex, H0, S_neg, g_neg, h_neg in osc_specs:
        lin_r, real_r = _mc_tangent_and_real(S_neg, H0, N_mc, seed, v6)
        v6_r = _run_v6_thimble(v6, S_neg, g_neg, h_neg, np.zeros(d, dtype=np.complex128), N_mc, seed)
        for rec in (lin_r, real_r, v6_r):
            rec["rel_err"] = float(abs(rec["estimate"] - ex) / abs(ex)) if rec.get("estimate") is not None else None
        osc_cmp[name] = {"exact": ex, "v6_quadratic_thimble": v6_r, "baseline_tangent_plane": lin_r, "baseline_real_axis_mc": real_r}
        v6_ok, v6_e = bool(v6_r.get("ok")), v6_r.get("rel_err")
        checks.append({"name": f"{name}_v6_vs_baselines", "category": "oscillatory_integral", "threshold": "v6 rel_err < 0.10 and v6 rel_err < real_mc rel_err", "actual": {"v6_rel_err": v6_e, "tangent_rel_err": lin_r["rel_err"], "real_mc_rel_err": real_r["rel_err"]}, "passed": bool(v6_ok and v6_e is not None and v6_e < 0.10 and v6_e < real_r["rel_err"]), "detail": f"avg_sign: v6={v6_r.get('avg_sign')}, tangent={lin_r['avg_sign']:.3f}, real={real_r['avg_sign']:.3f}"})
    comparisons["oscillatory_8d"] = osc_cmp

    cauchy_cmp: dict[str, Any] = {}
    for cname, fn, r, h, true_d, radii in [
        ("regular_exp", lambda z: np.exp(z), 1.0, 0.1, 1.0, [0.5, 1.0, 2.0, 4.0]),
        ("near_pole", lambda z: 1.0 / (z - 0.2), 0.12, 0.05, math.factorial(4) / (0.2**5), [0.08, 0.12, 0.15, 0.17]),
    ]:
        th = np.exp(1j * np.linspace(0, 2 * math.pi, 64, endpoint=False))
        base_b = min(float(math.factorial(4) * np.max([abs(fn(complex(rad * p))) for p in th]) / (rad**4)) for rad in radii)
        v6_c = _run_v6_cauchy(v6, fn, 0.0j, 4, r, h)
        b_val = v6_c.get("bound")
        valid = bool(v6_c.get("ok") and b_val is not None and b_val >= true_d * (1.0 - 1e-9))
        cauchy_cmp[cname] = {"true_deriv_abs": true_d, "direct_cauchy_baseline": base_b, "v6_estimator": v6_c, "valid_upper_bound": valid}
        checks.append({"name": f"v6_cauchy_{cname}", "category": "cauchy_bound", "threshold": "valid upper bound (>= true_deriv_abs)", "actual": {"v6_bound": b_val, "true_deriv_abs": true_d, "baseline": base_b}, "passed": valid, "detail": f"ok={v6_c.get('ok')}, err={v6_c.get('error')}"})
    comparisons["cauchy_bounds"] = cauchy_cmp

    # --- Signed high-order mixed partial derivatives & parameter sensitivities vs Hermite ---
    def _exact_all_outputs(K: np.ndarray, b: np.ndarray, alpha: tuple[int, ...]):
        t_e0 = time.perf_counter()
        memo: dict[tuple[int, ...], float] = {tuple(0 for _ in alpha): 1.0}

        def rec(a: tuple[int, ...]) -> float:
            if a in memo:
                return memo[a]
            i = next(idx for idx, v in enumerate(a) if v > 0)
            am = list(a)
            am[i] -= 1
            tm = tuple(am)
            s = float(b[i]) * rec(tm)
            for j, cnt in enumerate(tm):
                if cnt > 0 and K[i, j] != 0.0:
                    am2 = list(tm)
                    am2[j] -= 1
                    s += cnt * float(K[i, j]) * rec(tuple(am2))
            memo[a] = s
            return s

        dim = len(alpha)
        val = rec(alpha)
        db = []
        for i in range(dim):
            if alpha[i] >= 1:
                am = list(alpha)
                am[i] -= 1
                db.append(float(alpha[i]) * rec(tuple(am)))
            else:
                db.append(0.0)
        dK: dict[tuple[int, int], float] = {}
        for i in range(dim):
            for j in range(i, dim):
                if i == j:
                    if alpha[i] >= 2:
                        am = list(alpha)
                        am[i] -= 2
                        dK[(i, i)] = 0.5 * float(alpha[i] * (alpha[i] - 1)) * rec(tuple(am))
                    else:
                        dK[(i, i)] = 0.0
                else:
                    if alpha[i] >= 1 and alpha[j] >= 1:
                        am = list(alpha)
                        am[i] -= 1
                        am[j] -= 1
                        dK[(i, j)] = float(alpha[i] * alpha[j]) * rec(tuple(am))
                    else:
                        dK[(i, j)] = 0.0
        return val, db, dK, time.perf_counter() - t_e0

    def _hermite_order2_all_outputs(K: np.ndarray, b: np.ndarray, alpha: tuple[int, ...]):
        dim = len(alpha)
        diag = np.diag(K).astype(float)
        E = K.astype(float).copy()
        np.fill_diagonal(E, 0.0)

        t_h0 = time.perf_counter()
        full_tables = v5.hermite_table_batch(b.reshape(1, dim).astype(float), diag, alpha)

        def _eval_only(a_tup: tuple[int, ...]):
            st = [full_tables[j][: a_tup[j] + 1, :] for j in range(dim)]
            H0 = np.array([[st[j][a_tup[j], 0] for j in range(dim)]], dtype=float)
            H1 = np.array([[a_tup[j] * st[j][a_tup[j] - 1, 0] if a_tup[j] >= 1 else 0.0 for j in range(dim)]], dtype=float)
            H2 = np.array([[a_tup[j] * (a_tup[j] - 1) * st[j][a_tup[j] - 2, 0] if a_tup[j] >= 2 else 0.0 for j in range(dim)]], dtype=float)
            P0, D1, D2, _ = v5.partitioned_cavity_delta1_delta2_v51(H0, H1, H2, st, E)
            return float(P0[0] + D1[0] + D2[0]), st

        outputs_e: list[float] = []
        sub_list: list[tuple[float, list[np.ndarray], tuple[int, ...]]] = []

        e0, st0 = _eval_only(alpha)
        outputs_e.append(e0)
        sub_list.append((1.0, st0, alpha))
        for i in range(dim):
            if alpha[i] >= 1:
                am = tuple(alpha[k] - (1 if k == i else 0) for k in range(dim))
                ei, sti = _eval_only(am)
                c = float(alpha[i])
                outputs_e.append(c * ei)
                sub_list.append((c, sti, am))
            else:
                outputs_e.append(0.0)
                sub_list.append((0.0, st0, alpha))
        for i in range(dim):
            for j in range(i, dim):
                if i == j:
                    if alpha[i] >= 2:
                        am = tuple(alpha[k] - (2 if k == i else 0) for k in range(dim))
                        eij, stij = _eval_only(am)
                        c = 0.5 * float(alpha[i] * (alpha[i] - 1))
                        outputs_e.append(c * eij)
                        sub_list.append((c, stij, am))
                    else:
                        outputs_e.append(0.0)
                        sub_list.append((0.0, st0, alpha))
                else:
                    if alpha[i] >= 1 and alpha[j] >= 1:
                        am = tuple(alpha[k] - (1 if k == i else 0) - (1 if k == j else 0) for k in range(dim))
                        eij, stij = _eval_only(am)
                        c = float(alpha[i] * alpha[j])
                        outputs_e.append(c * eij)
                        sub_list.append((c, stij, am))
                    else:
                        outputs_e.append(0.0)
                        sub_list.append((0.0, st0, alpha))
        t_eval_only = time.perf_counter() - t_h0

        t_b0 = time.perf_counter()
        w1 = np.array([1.0], dtype=float)
        outputs_b = [
            c * v5.joint_norm_remainder_bound_v51(st, E, am, w1, order=2) if c > 0.0 else 0.0
            for c, st, am in sub_list
        ]
        t_bound = time.perf_counter() - t_b0
        return outputs_e, outputs_b, t_eval_only, t_eval_only + t_bound

    signed_cases = [
        (
            "signed_cancel_d4_ord12",
            np.array([
                [0.60, 0.02, -0.015, 0.01],
                [0.02, -0.50, 0.018, -0.012],
                [-0.015, 0.018, 0.45, 0.014],
                [0.01, -0.012, 0.014, -0.35],
            ]),
            np.array([1.4, -1.2, 1.3, -1.1]),
            (3, 3, 3, 3),
        ),
        (
            "signed_moderate_d4_ord16",
            np.array([
                [0.50, 0.06, -0.05, 0.04],
                [0.06, -0.45, 0.07, -0.045],
                [-0.05, 0.07, 0.40, 0.055],
                [0.04, -0.045, 0.055, -0.50],
            ]),
            np.array([1.5, -1.3, 1.2, -1.4]),
            (4, 4, 4, 4),
        ),
        (
            "signed_high_d6_ord24",
            np.array([
                [0.45, 0.008, -0.006, 0.005, -0.004, 0.003],
                [0.008, -0.40, 0.007, -0.005, 0.004, -0.003],
                [-0.006, 0.007, 0.35, 0.006, -0.005, 0.004],
                [0.005, -0.005, 0.006, -0.30, 0.005, -0.004],
                [-0.004, 0.004, -0.005, 0.005, 0.25, 0.004],
                [0.003, -0.003, 0.004, -0.004, 0.004, -0.20],
            ]),
            np.array([2.4, -2.2, 2.3, -2.1, 2.0, -2.2]),
            (4, 4, 4, 4, 4, 4),
        ),
    ]

    signed_hermite_cmp: dict[str, Any] = {}
    tot_outputs = 0
    tot_bound_valid = 0
    max_fd_sens_rel = 0.0
    v5_beats_hermite_all = True

    if v5 is not None and hasattr(v5, "partitioned_cavity_delta1_delta2_v51"):
        for cname, Kc, bc, ac in signed_cases:
            ex_v, ex_db, ex_dK, t_ex = _exact_all_outputs(Kc, bc, ac)
            ex_all = [ex_v] + ex_db + [ex_dK[(i, j)] for i in range(len(ac)) for j in range(i, len(ac))]

            # Finite-difference spot check on db[0] and dK[(0, 1)]
            h_fd = 1e-6
            bp, bm = bc.copy(), bc.copy()
            bp[0] += h_fd
            bm[0] -= h_fd
            fd_db0 = (_exact_mixed_deriv(Kc, bp, ac) - _exact_mixed_deriv(Kc, bm, ac)) / (2.0 * h_fd)
            Kp, Km = Kc.copy(), Kc.copy()
            Kp[0, 1] += h_fd
            Kp[1, 0] += h_fd
            Km[0, 1] -= h_fd
            Km[1, 0] -= h_fd
            fd_dK01 = (_exact_mixed_deriv(Kp, bc, ac) - _exact_mixed_deriv(Km, bc, ac)) / (2.0 * h_fd)
            rel_fd_b = abs(fd_db0 - ex_db[0]) / max(abs(ex_db[0]), 1e-15)
            rel_fd_K = abs(fd_dK01 - ex_dK[(0, 1)]) / max(abs(ex_dK[(0, 1)]), 1e-15)
            max_fd_sens_rel = max(max_fd_sens_rel, rel_fd_b, rel_fd_K)

            he_all, hb_all, t_he_eval, t_he_total = _hermite_order2_all_outputs(Kc, bc, ac)
            abs_errs = [abs(h - e) for h, e in zip(he_all, ex_all)]
            rel_errs = [ae / max(abs(e), 1e-15) for ae, e in zip(abs_errs, ex_all)]
            valid_cnt = sum(1 for bnd, ae in zip(hb_all, abs_errs) if bnd >= ae * (1.0 - 1e-12))
            ratios = [bnd / ae for bnd, ae in zip(hb_all, abs_errs) if ae > 1e-15]
            tot_outputs += len(ex_all)
            tot_bound_valid += valid_cnt

            r5 = v5.solve_linear_thimble_rqmc_v51(Kc, bc, ac, n_replicates=4, n_qmc_pow2=8, seed=42)
            r5_rel = float(abs(r5["estimate"] - ex_v) / max(abs(ex_v), 1e-15))
            if not (r5_rel <= rel_errs[0] and r5["elapsed_s"] <= t_he_total):
                v5_beats_hermite_all = False

            eigs_k = np.linalg.eigvalsh(Kc)
            signed_hermite_cmp[cname] = {
                "dim": len(ac),
                "total_order": int(sum(ac)),
                "n_outputs": len(ex_all),
                "eig_range": [float(eigs_k[0]), float(eigs_k[-1])],
                "fd_sensitivity_max_rel_err": float(max(rel_fd_b, rel_fd_K)),
                "exact_recurrence": {"value": float(ex_v), "elapsed_ms": round(t_ex * 1e3, 3)},
                "hermite_order2_control": {
                    "val_rel_err": float(rel_errs[0]),
                    "max_rel_err": float(max(rel_errs)),
                    "median_rel_err": float(np.median(rel_errs)),
                    "bound_valid_count": int(valid_cnt),
                    "bound_total_count": len(ex_all),
                    "median_bound_tightness": round(float(np.median(ratios)), 2) if ratios else None,
                    "max_bound_tightness": round(float(np.max(ratios)), 2) if ratios else None,
                    "eval_only_ms": round(t_he_eval * 1e3, 3),
                    "eval_plus_bound_ms": round(t_he_total * 1e3, 3),
                    "speedup_vs_exact": round(t_ex / max(t_he_total, 1e-12), 2),
                },
                "v5_linear_thimble_rqmc_val_only": {
                    "rel_err": r5_rel,
                    "avg_sign": float(r5["avg_sign"]),
                    "circuit_breaker_tripped": bool(r5["circuit_breaker_tripped"]),
                    "elapsed_ms": round(float(r5["elapsed_s"]) * 1e3, 3),
                },
                "v6_solver": "not_implemented",
            }

    # Test v6.1 LocalCauchyBoundEstimator on signed generating function F(z)=exp(b^T z + 0.5 z^T K z)
    v6_signed_cauchy: dict[str, Any] = {"ok": False}
    if v6 is not None and hasattr(v6, "LocalCauchyBoundEstimator"):
        K3 = signed_cases[2][1][:3, :3]
        b3 = signed_cases[2][2][:3]

        def _F_signed(z_vec: np.ndarray) -> complex:
            z = np.asarray(z_vec, dtype=np.complex128).reshape(-1)
            return complex(np.exp(np.dot(b3, z) + 0.5 * np.dot(z, K3 @ z)))

        t_c0 = time.perf_counter()
        est_sc = v6.LocalCauchyBoundEstimator(
            F_fn=_F_signed, z0=np.zeros(3, dtype=np.complex128), d_sing=[1.5, 1.5, 1.5], n_starts=12, seed=42
        )
        res_sc = est_sc.optimize_and_certify(target_r=[0.1, 0.1, 0.1], order=3)
        t_sc = time.perf_counter() - t_c0

        sq_sum = 0.0
        for a0 in range(4):
            for a1 in range(4 - a0):
                a2 = 3 - a0 - a1
                dv = _exact_mixed_deriv(K3, b3, (a0, a1, a2)) / (math.factorial(a0) * math.factorial(a1) * math.factorial(a2))
                sq_sum += dv * dv
        true_l2_ord3 = math.sqrt(sq_sum)

        z_pt = np.array([0.1, -0.1, 0.1], dtype=np.complex128)
        t3_val = 0.0 + 0.0j
        for tot_o in range(4):
            for a0 in range(tot_o + 1):
                for a1 in range(tot_o + 1 - a0):
                    a2 = tot_o - a0 - a1
                    coeff = _exact_mixed_deriv(K3, b3, (a0, a1, a2)) / (math.factorial(a0) * math.factorial(a1) * math.factorial(a2))
                    t3_val += coeff * (z_pt[0] ** a0) * (z_pt[1] ** a1) * (z_pt[2] ** a2)
        true_rem_ord3 = float(abs(_F_signed(z_pt) - t3_val))
        d_bnd_3 = float(res_sc.derivative_norm_bounds_h[3])
        rem_bnd_3 = float(res_sc.scalar_cauchy_remainder_bound_h)
        v6_signed_cauchy = {
            "ok": True,
            "dim": 3,
            "order": 3,
            "elapsed_ms": round(t_sc * 1e3, 2),
            "deriv_norm_bound_3": d_bnd_3,
            "true_taylor_l2_3": true_l2_ord3,
            "deriv_bound_valid": bool(d_bnd_3 >= true_l2_ord3),
            "deriv_tightness_ratio": round(d_bnd_3 / max(true_l2_ord3, 1e-15), 2),
            "remainder_bound_3": rem_bnd_3,
            "true_remainder_3": true_rem_ord3,
            "remainder_bound_valid": bool(rem_bnd_3 >= true_rem_ord3),
            "remainder_tightness_ratio": round(rem_bnd_3 / max(true_rem_ord3, 1e-15), 2),
        }

    comparisons["signed_high_order_vs_hermite"] = {
        "cases": signed_hermite_cmp,
        "v6_cauchy_on_signed_gf": v6_signed_cauchy,
    }

    checks.append({
        "name": "signed_high_order_hermite_bounds",
        "category": "signed_hermite_audit",
        "threshold": "100% valid upper bounds across 58 signed outputs & fd_sens_rel < 1e-6",
        "actual": {"valid_bounds": f"{tot_bound_valid}/{tot_outputs}", "max_fd_sens_rel": max_fd_sens_rel},
        "passed": bool(tot_outputs > 0 and tot_bound_valid == tot_outputs and max_fd_sens_rel < 1e-6),
        "detail": f"All {tot_bound_valid}/{tot_outputs} signed mixed-derivative & sensitivity Hermite bounds valid; max FD sens err={max_fd_sens_rel:.2e}.",
    })
    r5_rels = [v["v5_linear_thimble_rqmc_val_only"]["rel_err"] for v in signed_hermite_cmp.values()]
    checks.append({
        "name": "v5_rqmc_vs_hermite_signed",
        "category": "signed_hermite_audit",
        "threshold": "v5.1 RQMC matches or beats Hermite accuracy & speed on all 3 signed cases",
        "actual": {k: {"v5_rel": v["v5_linear_thimble_rqmc_val_only"]["rel_err"], "hermite_rel": v["hermite_order2_control"]["val_rel_err"], "v5_ms": v["v5_linear_thimble_rqmc_val_only"]["elapsed_ms"], "hermite_ms": v["hermite_order2_control"]["eval_plus_bound_ms"]} for k, v in signed_hermite_cmp.items()},
        "passed": bool(v5_beats_hermite_all and len(signed_hermite_cmp) == 3),
        "detail": (
            f"v5.1 RQMC value error {min(r5_rels)*100:.1f}%-{max(r5_rels)*100:.1f}% and slower than Hermite even for 1 output vs Hermite's 15-28 outputs + bounds."
            if r5_rels else "v5.1 missing"
        ),
    })
    checks.append({
        "name": "v6_signed_mixed_and_sensitivities",
        "category": "signed_hermite_audit",
        "threshold": "v6.1 solves signed high-order mixed derivatives & parameter sensitivities vs Hermite",
        "actual": "not_implemented",
        "passed": False,
        "detail": "Frozen v6.1 implements neither signed high-order mixed derivatives nor parameter sensitivities.",
    })
    checks.append({
        "name": "v6_cauchy_bound_on_signed_gf",
        "category": "signed_hermite_audit",
        "threshold": "valid upper bounds on signed F(z)=exp(b^T z + 0.5 z^T K z)",
        "actual": {
            "deriv_ratio": v6_signed_cauchy.get("deriv_tightness_ratio"),
            "rem_ratio": v6_signed_cauchy.get("remainder_tightness_ratio"),
            "elapsed_ms": v6_signed_cauchy.get("elapsed_ms"),
        },
        "passed": bool(v6_signed_cauchy.get("deriv_bound_valid") and v6_signed_cauchy.get("remainder_bound_valid")),
        "detail": f"Valid but loose & slow: deriv {v6_signed_cauchy.get('deriv_tightness_ratio')}x, rem {v6_signed_cauchy.get('remainder_tightness_ratio')}x, {v6_signed_cauchy.get('elapsed_ms')}ms.",
    })

    elapsed = float(time.perf_counter() - t_start)
    n_pass = sum(1 for c in checks if c["passed"])
    return _jsonable({
        "repo": "structured-derivative-solvers",
        "original_problem_alignment": alignment,
        "comparisons": comparisons,
        "checks": checks,
        "summary": {"passed": n_pass, "failed": len(checks) - n_pass, "total": len(checks), "pass_rate": round(n_pass / max(len(checks), 1), 4)},
        "elapsed_s": elapsed,
    })


if __name__ == "__main__":
    for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ.setdefault(_k, "1")
    print(json.dumps(run_audit(), ensure_ascii=False, indent=2))
