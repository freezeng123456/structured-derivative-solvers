# v7 Forensic-Audited Hybrid Linked-Cluster Solver (`structured-derivative-solvers`)

## 1. Executive Summary

Following **18 independent forensic audits** (Audits #1–#18) on the original problem contract—computing the split natural logarithm of $D^\alpha f(0)$ for $f(x)=\exp(b^\top x + \frac{1}{2}x^\top K x)$ **and all $4n$ first-order logarithmic elasticities** (`gb, gd, gu, gv`) to $\le 10^{-9}$ relative error (65-digit `Decimal` scoring matching `Residue/race.py`)—this directory lands the hardened **v7 Hybrid Linked-Cluster Solver** (`a1_dd_hybrid.hpp`, `v7_evaluate.cpp`) while leaving `Residue/` and `Residue/FROZEN.sha256` completely untouched.

- **Frozen Heldout Verification (Apple Silicon, single-threaded, 3 rounds)**:
  - `Residue/FROZEN.sha256`: **PASS** (100% intact).
  - **262 / 262 outputs $\le 10^{-9}$** across all 14 frozen cases (`case01`–`case14`).
  - **10 / 14 cases (`case05`–`case14`)** accepted on the portable double-double `A1-dd` fast path (`0.023–0.152 ms`), with explicit 2-loop $|c_2|$ matching true relative error to 4 significant digits on `case05`–`case13`.
  - **Total 14-case single-threaded CPU**: `Residue = 125.001 ms` vs `Hybrid(c2) = 11.671 ms` (**10.71× overall speedup**; `6.6×–277.3×` on `case05`–`case14`; `case01`–`case04` fallback accounts for `92.4%` of Hybrid CPU).
- **Adversarial Counterexample Suite**: **7 / 7 PASS (0 False Accepts, 0 False Rejects)** covering Audits #12, #14, #15, #16, and #18 (`W1_AB`, `W2_extA`, `CE-B1`, `CE-B2`, mixed-scale subnormal $b$, weak partial cut, large-$b$ short-circuit).

## 2. Confirmed Dead Ends & 18-Audit Hardening Log

| Audits | Key Findings & Verified Fixes |
|---|---|
| **#1–#5** | **STOP** on general Hermite+Cavity: `m_joint` unsound (`Paley_C5` `1.28×`, SPD diagonal `2.03×–2.77×`), `m_entry` `93.1%` vacuous (`67/72`), adaptive rank `76×–482×` slower than `B0`. |
| **#6–#10** | Aligned to full $1+4n$ contract; dropped `B0` (`0.85×` on cold `case01`); built portable double-double `A1-dd` (`2.92×–3.98×` faster than `__float128`, exact `10/14` heldout, `9.53×` Xeon 8481C CPU speedup). Precision boundary is strictly $\min_i \alpha_i$. |
| **#11** | Eliminated gate self-cancellation via direct cancellation-free $\Delta$ ($\delta t = t^- - t^+$, `log1pmx`, $-\frac{1}{2}\log\det(I+P^+\delta H)$). Confirmed `Residue` dominates `Taylor` as odd-parity fallback (`160×` faster at `UHO`; `Taylor` emits silent `NaN` at $b=0$ and $b\le 10^{-320}$). |
| **#12** | Red-team audit (361 unseen cases) exposed 50/349 FAs on the original 4-stage gate (partial sign-flip leaks, accidental $c_1$ cancellation, compounded $\kappa(H)/\text{cr}$ DD rounding). Fixed (`50 -> 0` FAs) via exact $2(n-1)$ Edmonds-Karp min-cut $B_{\text{partial}} \ge 26 + \max(0, -\log\text{cr})$, unsigned $U_1$, and coupled $\text{cr}$ floor. |
| **#13** | Fixed $\delta t/\xi$ Newton iter-0 premature-stop trap via linear pre-step $\xi_0=(H^+)^{-1}(2s^+)$; fixed $t^+$ Newton Armijo backtracking & $d=b=0$ init; replaced cold 300-iter `common.hpp::saddle()` fallback (which crashes at $\kappa(H)\ge 13.28$) with **Newton-warm-started `Residue` fallback** (`13/15 -> 0/15` crashes); added subnormal $b$ pre-guard. |
| **#14** | Certified complex-saddle joint control via $(B_{\text{partial}}, U_1)$ and caught even-parity tiny-$b$ `gb` cancellation (`CE-B1` $b=10^{-28}$, `CE-B2` $b=10^{-36}$ `100%` error) $\to$ added $\sum s_i^+ \ge \text{cr\_floor}$ guard. |
| **#15–#16** | Fixed large-$b$ spurious root $\xi \approx -2 < -1$ (`sum_sp > 400` short-circuit), mixed-scale subnormal $b_j$ FAs (16 FAs $\to$ per-coordinate $b_i, s_i^+ \ge 10^{-295}$ guard), and near-zero $\xi_j$ crossing FRs (12 FRs $\to$ undamped row-scaled `COMPWISE_TIGHT_V2` + 3-step stagnation detector). |
| **#17–#18** | 450 fresh unseen cases (`seed=20261217`) found 0 elasticity/subnormal/$\xi$ FAs but 3 genuine 2-loop `log_value` FAs (`id=166/357/289`) inside `U1 <= 1.5e-4`. Audit #18 proved exact supremum $|c_2|/U_1^2 \to 4.000$ on $\mathbb{Z}_2$-symmetric bipartite soft modes, breaking **both** heuristic fixes (`U1 <= 4.0e-5` and `U1*sqrt(kH) <= 1.5e-4`) simultaneously via `W1_AB` (`val_err = 1.5735e-9`). Replaced heuristic `U1` gating with **explicit 2-loop $|c_2| \le 5\times 10^{-10} \land U_1 \le 10^{-3} \land B_{\text{partial}} \ge 26 + \max(0,-\log\text{cr})$** (`0/80` FA, `0/80` FR on unseen sweep) plus optional zero-fudge-factor provable Cauchy-torus bound `B_provable <= 1e-9` (`0/43` violations). |

## 3. Matched-Hardware Verification Results (Apple Silicon, Single-Threaded)

Command: `python3 v7_experiments/run_v7_verification.py` (3 rounds, median CPU ms, `VECLIB_MAXIMUM_THREADS=1`, 65-digit `Decimal` scoring against `Residue/heldout/*.ref`).

| Case | `Residue` (ms) | `Hybrid(c2)` (ms) | Fast Path | Max Rel Err | Exact `|c2|` |
|---|---:|---:|:---:|---:|---:|
| `case01` | 0.0416 | 0.0746 | NO | `2.793e-15` | `4.225e-05` |
| `case02` | 0.7433 | 0.8266 | NO | `6.473e-15` | `5.816e-06` |
| `case03` | 3.8013 | 4.1730 | NO | `1.266e-14` | `3.934e-06` |
| `case04` | 5.6445 | 5.7050 | NO | `1.386e-14` | `1.866e-06` |
| `case05` | 21.9330 | 0.1418 | YES | `8.187e-11` | `8.187e-11` |
| `case06` | 42.1840 | 0.1521 | YES | `3.318e-11` | `3.318e-11` |
| `case07` | 0.2212 | 0.0337 | YES | `1.041e-11` | `1.041e-11` |
| `case08` | 7.8485 | 0.0722 | YES | `5.673e-12` | `5.673e-12` |
| `case09` | 19.9090 | 0.1423 | YES | `4.108e-12` | `4.108e-12` |
| `case10` | 3.4833 | 0.0702 | YES | `1.151e-13` | `1.151e-13` |
| `case11` | 2.8890 | 0.0805 | YES | `2.992e-14` | `2.992e-14` |
| `case12` | 0.1781 | 0.0230 | YES | `8.424e-15` | `8.424e-15` |
| `case13` | 10.3560 | 0.1034 | YES | `1.035e-15` | `1.035e-15` |
| `case14` | 5.7685 | 0.0728 | YES | `8.949e-17` | `6.767e-17` |
| **Total** | **125.001** | **11.671** | **10/14** | **262/262 PASS** | **10.71×** |

### Adversarial Counterexample Suite (`a1_only` Gate Check)

| Counterexample | Expected | Actual | Gate Status | `|c2|` |
|---|:---:|:---:|---|---:|
| `Audit18_W1_AB` | REJECT | REJECT | `abs_c2_above_5e-10` | `1.573e-09` |
| `Audit18_W2_extA` | REJECT | REJECT | `abs_c2_above_5e-10` | `2.530e-07` |
| `Audit14_CE_B1_even_tiny_b` | REJECT | REJECT | `sum_sp_below_cr_floor` | `1.172e-10` |
| `Audit14_CE_B2_even_1e-36` | REJECT | REJECT | `sum_sp_below_cr_floor` | `1.172e-10` |
| `Audit16_mixed_subnormal_b` | REJECT | REJECT | `per_coord_subnormal_b` | `0.000e+00` |
| `Audit12_weak_partial_cut` | REJECT | REJECT | `B_partial_too_small` | `2.096e-15` |
| `Audit15_large_b_shortcircuit` | ACCEPT | ACCEPT | `PASS` | `7.402e-19` |

## 4. Honest Limitations & Scope Caveats

1. **Explicit $c_2$ Gate vs Provable Bound $B_{\text{provable}}$**: On `case05`–`case14`, the zero-fudge-factor Cauchy-torus bound `B_provable` (`hybrid_provable` mode) is rigorously sound (`0/43` violations) but conservative by $10^3\times$–$10^4\times$ on well-conditioned problems (e.g., `2.04e-8` on `case14` vs true error `8.95e-17`), so it falls back to `Residue` on all 14 frozen cases (`0.99×`). Production speed (`10.71×`) comes from the explicit 2-loop $|c_2| \le 5\times 10^{-10}$ gate, which is an asymptotic 2-loop gate (not a 3-loop proof), though Audit #18 verified `0/80` FA and `0/80` FR on fresh unseen samples.
2. **Small-$\mu$ Fallback Routing**: On uncompressed small-$\mu$ grids outside `heldout/`, `Residue` fallback can time out where `Taylor` is faster (Audit #17: `35/68` survived within 2 s); routing small-$\mu$ fallback to `Taylor` (for $b > 0$) remains a clean next step.
3. **Subnormal Odd-Parity Floor**: For odd $\sum \alpha_i$ with $\sum s_i^+ < 10^{-300}$, double-precision cancellation underflows in both `A1-dd` and `Residue`; `a1_dd_hybrid.hpp` now throws explicitly rather than returning silently corrupted elasticities.

## 5. Reproduce

```sh
python3 v7_experiments/run_v7_verification.py
```
