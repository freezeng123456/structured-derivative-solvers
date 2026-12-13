# Dense quadratic gradients with binary orders

Private internal comparison, 13 December 2026. All three solvers passed all 348 distinct log entries on their scored calls. The [matrix solver](diffuse.py) won five of six full-rank cases and two of three grouped cases on median total time. The full-rank cases each have one large order. The grouped cases have many large orders and collapse to a scalar quadratic. No timing conclusion follows here for full rank and many large orders together.

| Selected case | Bits | Entries | Matrix setup ms | Matrix total ms | Hermite total ms | Taylor total ms |
|---|---:|---:|---:|---:|---:|---:|
| 01, full rank | 92 | 6 | 0.283 | 0.322 | 0.261 | 1.472 |
| 06, full rank | 166 | 36 | 1.562 | 1.784 | 29.540 | 16.508 |
| 09, grouped | 125 | 153 | 1.650 | 2.018 | 1.983 | 3.316 |

The matrix method beat Taylor in all nine cases. The gap between Hermite and the matrix method in 09 is small enough to be sensitive to machine load. On 06 the process peaks including interpreter were 32.77, 34.66 and 33.14 MiB for the matrix method, Hermite and Taylor respectively. The maximum reference-adjusted absolute log error as a fraction of \(2^{-b}\) was below 0.000053, 0.00052 and \(5.7\cdot10^{-11}\) respectively. Each total includes fresh preparation. The [measurements](measurements.csv) also give first calls and setup, evaluation, process peak and worst errors. [All 90 records](runs.jsonl) include the intervals. These are machine-specific timings with unequal margins at the same requested precision.

## Reproduction and scope

The [frozen protocol](Protocol.md) and solvers have [manifest](FROZEN.sha256) digest `1f46ade0a156ff88aa21797c0cf64012c759957b5eea71f6d67710c8fbfedd53`. An independent internal agent generated the [held-out data](heldout/generate.py) after freeze. The [case manifest](heldout/SHA256SUMS) has digest `b2d098f7902a2d275afc7c1979447709d2ea3a99f40e591bb07e329dfd2f3026`. Both manifests passed verification. Run [the comparison](race.py) and [the scorer](score.py) in a scratch copy as specified in the protocol. The full-rank tests specify both signs, nonzero entries and exact determinant checks. All gradients are raw insertions, including repeated indices. A derivative with respect to the diagonal matrix element itself has a further factor of one half.

* The [matrix method](Method.md) uses a Newton solution checked by a contraction defect, a determinant, an inverse and optional matrix products. Its [analytic bound](../DiffuseCrit.md) controls small orders even when the smallest-order estimate is inconclusive. The [separate calculation](../ScoreCrit.md) verifies the second-order insertion formulas.
* The [Hermite control](control/hermite.py) shares the saddle equation and determinant. It uses direct Wick expectation and a separate [Gaussian bound](control/Hermite.md). Some higher-precision cases need one more expansion order under that conservative error estimate. This affects timing.
* The [Taylor control](taylor.py) uses an exact polynomial recurrence in the small variables and a scalar log-series recurrence in the large variable. See [the derivation](Method.md).
* The [reference](ref/reference.py) uses integer centered moments, separate binomial and cross-edge sums and reversed integer polynomial division. It shares the scalar log series and repeated-row reduction with Taylor. [Independent checks and limitations](ref/Reference.md) · [74 toy entries](ref/toy_check.log).

## Input checks

Use [checked.solve](checked.py) for new inputs. It verifies dimensions, rational pairs and full matrix symmetry before calling the unmodified method. After the experiment we found that the frozen solver alone checks symmetry only on representatives of identical rows. The invalid matrix with both rows equal to (0, 1/128) can slip through that check. The checked entry point rejects it. The [benchmark driver](race.py) already tested the full matrix before every timed call. The wrapper's extra validation cost is outside the reported times.

The [independent audit](../MarkerAudit.md) verifies the placement of the score radius after normalization. Exact rational checks of the Newton residual passed on the nine held-out cases. Separate tests enclosed 120 further nonzero entries and handled 13 infeasible markers.
