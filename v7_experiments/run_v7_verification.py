#!/usr/bin/env python3
"""Reproducible v7 verification & matched-hardware benchmark script.

Runs single-threaded Apple Silicon verification of:
1. All 14 frozen Residue/heldout/case01..case14 (262 outputs, 65-digit Decimal
   scoring matching Residue/race.py, <= 1e-9 pass threshold).
2. Curated Audit #12-#18 adversarial counterexample suite (0 False Accepts).
3. Frozen manifest integrity check (Residue/FROZEN.sha256).
"""

import json
import os
import platform
import statistics
import subprocess
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 65

ROOT = Path(__file__).resolve().parent.parent
V7_DIR = Path(__file__).resolve().parent
RESIDUE_DIR = ROOT / "Residue"
HELDOUT_DIR = RESIDUE_DIR / "heldout"

SINGLE_THREAD_ENV = os.environ.copy()
for k in (
    "VECLIB_MAXIMUM_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
):
    SINGLE_THREAD_ENV[k] = "1"


def score_output(stdout_text: str, case_path: Path):
    ref_data = json.loads(Path(str(case_path) + ".ref").read_text())
    ref = [Decimal(s) for s in ref_data["ref"]]
    vals = [
        Decimal.from_float(float(tok))
        for tok in stdout_text.splitlines()[0].split()
    ]
    assert len(vals) == len(ref) + 1, f"len mismatch: {len(vals)} vs {len(ref)+1}"
    errs = [abs((vals[0] + vals[1] - ref[0]).exp() - Decimal(1))]
    for x, y in zip(vals[2:], ref[1:]):
        if y:
            errs.append(abs(x / y - Decimal(1)))
        else:
            errs.append(Decimal(0) if x == 0 else Decimal(1))
    return [float(e) for e in errs]


def parse_diag(line: str):
    parts = line.split()
    return {
        "first_sec": float(parts[0]),
        "avg_sec": float(parts[1]),
        "maxrss": int(parts[2]),
        "used_fast_path": bool(int(parts[3])),
        "status": parts[4],
        "U1": float(parts[5]),
        "c1": float(parts[6]),
        "c2": float(parts[7]),
        "B_partial": float(parts[8]),
        "B_provable": float(parts[9]),
        "kH": float(parts[10]),
        "cr": float(parts[11]),
        "xi_iters": int(parts[12]),
    }


def fmt_case(alpha, b, d, u, v):
    n = len(alpha)
    lines = [
        str(n),
        " ".join(str(x) for x in alpha),
        " ".join(f"{x:.17g}" for x in b),
        " ".join(f"{x:.17g}" for x in d),
        " ".join(f"{x:.17g}" for x in u),
        " ".join(f"{x:.17g}" for x in v),
    ]
    return "\n".join(lines) + "\n"


def build_binaries():
    subprocess.run(["sh", str(V7_DIR / "build.sh")], check=True)


def run_heldout_benchmark(rounds: int = 3):
    cases = sorted(HELDOUT_DIR.glob("case??.txt"))
    assert len(cases) == 14
    bin_path = str(V7_DIR / "v7_evaluate")
    results = {}

    for case_path in cases:
        name = case_path.stem
        inp = case_path.read_text()
        per_mode = {}
        for mode in ("residue", "hybrid", "hybrid_provable"):
            times = []
            last_errs = None
            last_diag = None
            for _ in range(rounds):
                p = subprocess.run(
                    [bin_path, mode],
                    input=inp,
                    capture_output=True,
                    text=True,
                    env=SINGLE_THREAD_ENV,
                    timeout=180,
                    check=True,
                )
                lines = p.stdout.splitlines()
                last_errs = score_output(p.stdout, case_path)
                last_diag = parse_diag(lines[1])
                times.append(last_diag["avg_sec"] * 1e3)  # ms
            per_mode[mode] = {
                "median_ms": round(statistics.median(times), 6),
                "val_err": last_errs[0],
                "max_grad_err": max(last_errs[1:]),
                "max_err": max(last_errs),
                "ok": all(e <= 1e-9 for e in last_errs),
                "used_fast_path": last_diag["used_fast_path"],
                "status": last_diag["status"],
                "U1": last_diag["U1"],
                "c2": last_diag["c2"],
                "B_partial": last_diag["B_partial"],
                "B_provable": last_diag["B_provable"],
                "kH": last_diag["kH"],
            }
        results[name] = per_mode
    return results


def run_adversarial_suite():
    """Verify 0 False Accepts on Audit #12-#18 adversarial counterexamples."""
    bin_path = str(V7_DIR / "v7_evaluate")
    cases = [
        # Audit #18 W1_AB: breaks BOTH U1<=4.0e-5 AND U1*sqrt(kH)<=1.5e-4 simultaneously
        (
            "Audit18_W1_AB",
            fmt_case(
                [87625, 87625],
                [100.0, 100.0],
                [5600.0, 5600.0],
                [81925.0, 1.0],
                [1.0, 1.0],
            ),
            False,  # must REJECT fast-path (true 2-loop err = 1.5735e-9 > 1e-9)
        ),
        # Audit #18 W2_extA: kH=1000, U1=3.84e-5, true val_err=5.75e-9
        (
            "Audit18_W2_extA",
            fmt_case(
                [500000, 500000],
                [100.0, 100.0],
                [400.0, 400.0],
                [499500.0, 1.0],
                [1.0, 1.0],
            ),
            False,
        ),
        # Audit #14 CE-B1: even-parity tiny-b gb cancellation (b=1e-28)
        (
            "Audit14_CE_B1_even_tiny_b",
            fmt_case(
                [10000, 10000],
                [1e-28, 1e-28],
                [1.0, 1.0],
                [0.5, 0.5],
                [0.5, 0.5],
            ),
            False,
        ),
        # Audit #14 CE-B2: even-parity ultra-tiny-b gb 100% cancellation (b=1e-36)
        (
            "Audit14_CE_B2_even_1e-36",
            fmt_case(
                [10000, 10000],
                [1e-36, 1e-36],
                [1.0, 1.0],
                [0.5, 0.5],
                [0.5, 0.5],
            ),
            False,
        ),
        # Audit #16 Attack 4: mixed-scale subnormal b_j bypassing aggregate sum_sp
        (
            "Audit16_mixed_subnormal_b",
            fmt_case(
                [50000, 50000, 50000],
                [10.0, 1e-310, 10.0],
                [1.0, 1.0, 1.0],
                [0.2, 0.2, 0.2],
                [0.2, 0.2, 0.2],
            ),
            False,
        ),
        # Audit #12 Family E: weak partial cut (B_partial << 26)
        (
            "Audit12_weak_partial_cut",
            fmt_case(
                [50000, 50000, 50000],
                [0.01, 0.01, 0.01],
                [1.0, 1.0, 1.0],
                [1e-5, 1e-5, 1e-5],
                [1e-5, 1e-5, 1e-5],
            ),
            False,
        ),
        # Audit #15 Suite 3: large-b regime (sum_sp > 400) must ACCEPT cleanly without spurious xi<-1
        (
            "Audit15_large_b_shortcircuit",
            fmt_case(
                [100000, 100000, 100000],
                [1e4, 1e4, 1e4],
                [1.0, 1.0, 1.0],
                [0.1, 0.1, 0.1],
                [0.1, 0.1, 0.1],
            ),
            True,
        ),
    ]

    summary = []
    for name, inp, expect_accept in cases:
        p = subprocess.run(
            [bin_path, "a1_only", "notime"],
            input=inp,
            capture_output=True,
            text=True,
            env=SINGLE_THREAD_ENV,
            timeout=30,
            check=True,
        )
        diag = parse_diag(p.stdout.splitlines()[1])
        passed = (diag["used_fast_path"] == expect_accept)
        summary.append(
            {
                "name": name,
                "expect_accept": expect_accept,
                "actual_accept": diag["used_fast_path"],
                "status": diag["status"],
                "U1": diag["U1"],
                "c2": diag["c2"],
                "B_partial": diag["B_partial"],
                "kH": diag["kH"],
                "passed": passed,
            }
        )
    return summary


def main():
    build_binaries()
    # Verify frozen manifest untouched
    shasum = subprocess.run(
        ["shasum", "-a", "256", "-c", "FROZEN.sha256"],
        cwd=str(RESIDUE_DIR),
        capture_output=True,
        text=True,
    )
    frozen_ok = (shasum.returncode == 0)

    heldout = run_heldout_benchmark(rounds=3)
    adversarial = run_adversarial_suite()

    total_res_ms = sum(v["residue"]["median_ms"] for v in heldout.values())
    total_hyb_ms = sum(v["hybrid"]["median_ms"] for v in heldout.values())
    total_prov_ms = sum(v["hybrid_provable"]["median_ms"] for v in heldout.values())

    all_heldout_ok = all(
        v["hybrid"]["ok"] and v["hybrid_provable"]["ok"] and v["residue"]["ok"]
        for v in heldout.values()
    )
    all_adv_ok = all(item["passed"] for item in adversarial)

    payload = {
        "machine": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "processor": platform.processor(),
        },
        "frozen_manifest_ok": frozen_ok,
        "all_heldout_ok": all_heldout_ok,
        "all_adversarial_ok": all_adv_ok,
        "totals_ms": {
            "residue": round(total_res_ms, 4),
            "hybrid_c2": round(total_hyb_ms, 4),
            "hybrid_provable": round(total_prov_ms, 4),
            "speedup_hybrid_c2_vs_residue": round(total_res_ms / total_hyb_ms, 3),
            "speedup_hybrid_provable_vs_residue": round(total_res_ms / total_prov_ms, 3),
        },
        "heldout": heldout,
        "adversarial": adversarial,
    }
    out_path = V7_DIR / "results.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"FROZEN.sha256 OK: {frozen_ok}")
    print(f"14 Heldout Cases (262 outputs <= 1e-9): {'PASS' if all_heldout_ok else 'FAIL'}")
    print(f"Adversarial Suite ({sum(x['passed'] for x in adversarial)}/{len(adversarial)}): {'PASS' if all_adv_ok else 'FAIL'}")
    print(f"Total CPU ms (14 cases): Residue={total_res_ms:.3f}, Hybrid(c2)={total_hyb_ms:.3f} ({total_res_ms/total_hyb_ms:.2f}x), Hybrid(provable)={total_prov_ms:.3f} ({total_res_ms/total_prov_ms:.2f}x)")
    print()
    print(f"{'Case':<8} {'Res(ms)':>9} {'Hyb(ms)':>9} {'Fast':>5} {'HybMaxErr':>11} {'|c2|':>10} {'B_prov':>10}")
    for k, v in heldout.items():
        h = v["hybrid"]
        r = v["residue"]
        p = v["hybrid_provable"]
        print(
            f"{k:<8} {r['median_ms']:9.4f} {h['median_ms']:9.4f} "
            f"{'YES' if h['used_fast_path'] else 'NO':>5} {h['max_err']:11.3e} "
            f"{abs(h['c2']):10.3e} {p['B_provable']:10.3e}"
        )
    print("\nAdversarial Suite:")
    for item in adversarial:
        print(
            f"  {item['name']:<30} expect={item['expect_accept']} "
            f"actual={item['actual_accept']} status={item['status']} "
            f"|c2|={abs(item['c2']):.3e} pass={item['passed']}"
        )

    if not (frozen_ok and all_heldout_ok and all_adv_ok):
        sys.exit(1)


if __name__ == "__main__":
    main()
