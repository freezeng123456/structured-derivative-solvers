# Mixed derivatives by summing selected counts

Private research prototype, 13 December 2026. [Method](Method.md) · [C++ kernel](residue.hpp) · [Error estimates](Alias.md) · [Internal audit](ResidueReview.md) · [Precedents](Prior.md).

For \(f(x)=\exp(b^T x+x^TKx/2)\) with \(K_{ii}=d_i\), \(K_{ij}=K_{ji}=u_i v_j\) for \(i<j\), compute a specified \(D^\alpha f(0)\) and its sensitivities to **every** entry of \(b,d,u,v\). The algorithm uses the rank-one structure across each ordered cut. The full matrix can have full rank. Parameters and active repeats must be positive. The solver returns a split natural logarithm of the derivative and the logarithmic sensitivities. Endpoint sensitivities with no corresponding edge are exactly zero. For an ordinary gradient multiply each sensitivity by the derivative and divide by its input parameter.

## Frozen results

The [protocol](Protocol.md) and [hashes](FROZEN.sha256) preceded [independent case generation](heldout/Generation.md). All 14 cases passed all 262 requested entries. The largest relative errors were \(3.44\cdot10^{-15}\) for the derivative and \(4.01\cdot10^{-14}\) for an active gradient. The test threshold was \(10^{-9}\). The Fourier–Taylor method also passed every case. The Hermite control passed all six eligible cases and the unit-stride control passed all four small cases. The [reference solver](reference.py) uses integers in the small cases and a separate ball-arithmetic Fourier expansion in the others. See the [reference review](ReferenceReview.md).

The candidate won **8 of 14** comparisons both for first calls and for complete warm calls including new setup. It lost all four small cases and the two smallest medium cases. The median across the 14 paired complete-call speed ratios was 2.46. The largest ratio was 222 on case 12. The last five cases all favored the candidate, with a smaller process peak than the tested alternatives. These results are descriptive of this machine and input distribution. The large cases had three to five coordinates. Only the designated first large case used the costlier [direct Hermite control](Hermite.md). The [Fourier–Taylor control](Taylor.md) was included throughout.

| Case | Total order | Stride | Complete ms | Hermite ms | Taylor ms | Peak MiB, candidate / Taylor |
|---|---:|---:|---:|---:|---:|---:|
| 03 | 616 | 1 | 5.77 | 0.237 | 4.19 | 11.2 / 5.98 |
| 06 | 197,346 | 11 | 69.2 | — | 38.7 | 21.5 / 7.89 |
| 10 | 2,185,427 | 63 | 4.67 | 1,110 | 90.1 | 7.56 / 11.0 |
| 14 | 92,968,487 | 359 | 9.60 | — | 1,360 | 8.86 / 39.8 |

These individual times are medians. The speed ratios use paired rounds as frozen, so the ratio of two displayed medians can differ from a reported speed ratio. RSS covers the full process. Preparation is charged to each complete call. The separate preparation column counts precomputation moved outside the reusable solve. The controls keep their method-specific work inside the solve.

[All comparisons](comparisons.csv) · [Setup, first call, reuse, peak memory and errors](measurements.csv) · [Raw 114 runs](raw.jsonl) · [Score log](score.log) · [Reference log](references.log).

## Reproduce on Apple silicon

From this folder the executable requires C++17 and Accelerate. Scoring and timing use standard Python 3. The stored cases and oracle outputs suffice for timing. Regeneration of the references used python-flint 0.9.0 with assertions enabled.

~~~sh
shasum -a 256 -c FROZEN.sha256
sh build.sh
./evaluate residue < heldout/case10.txt
python3 race.py rerun.jsonl
~~~

The five input rows following the dimension are \(\alpha,b,d,u,v\). For the first two output numbers reconstruct the logarithm by adding their exact binary64 values at extended precision. The remaining first-line entries give the \(b,d,u,v\) sensitivities in order. The second line gives preparation, first solve without preparation, warm reuse, warm total in seconds, maximum RSS in bytes and stride. To recompute the supplied tables run `python3 score.py` in a scratch copy with the chosen records named raw.jsonl. To regenerate the references in that scratch copy use `python3 reference.py heldout/case??.txt`.

The algorithm is deterministic. It evaluates no directional Taylor derivatives and samples no random perturbations of the input. The broad derivation of repeated Gaussian coefficients and the exact recurrence have precedents. Any novelty in the residue method is unverified.

## Extensions beyond the quadratic kernel

* [Fixed monomials and arbitrary binary orders](Fiber/Theorem.md) with a [second sampling bound](Fiber/Dual.md), [prior work](Fiber/FiberPrior.md) and an [interval test at extreme rates](Fiber/rare/README.md).
* [Factorial sums on polytopes](Fiber/Weighted.md), [internal review](Fiber/MultinomialReview.md) and [literature comparison](Fiber/WeightPrior.md). This route permits varying binary monomial exponents.
* [Powers, implicit equations and Markov counts](Fiber/Application.md) and [growing graphs with bounded nullity](Fiber/Nullity.md). See the [independent internal review](Fiber/NullAudit.md) on the support test and gradients.

These are separate mathematical results. The timings above refer only to the frozen quadratic implementation.

[Complex coefficients](Fiber/PhaseCrit.md) require a modified stride for accuracy against the absolute mass. Under a bound on interaction strength, the [logarithmic algorithm](Saddle/README.md) instead gives relative accuracy even with extensive cancellation.
