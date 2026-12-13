# Nine held-out tests with signed long interactions

Private internal benchmark. The general characteristic-function method passed every accuracy check and lost every speed comparison to the specialized Hermite expansion. The log-series Taylor control was slower than both on all nine cases.

For \(M=2^E\), each derivative order is between \(M\) and \(5M/4\). The exponent contains signed diagonal quadratics, linear terms balancing the mean and one to three interactions of degree between \(\sqrt M/2\) and \(2\sqrt M\). The value and **all** ordinary coefficient gradients are evaluated at that balance, holding the other coefficients fixed. The independent generator chose nine inputs comparing dimensions two, four and six at requested precision 92, 104 and 140 bits. This tests very long monomials with a separable quadratic component. It gives no evidence about runtime on dense quadratic interactions.

| Case | Entries | Bits | Phase setup ms | Phase total ms | Hermite total ms | Taylor total ms |
|---|---:|---:|---:|---:|---:|---:|
| 01 | 6 | 92 | 0.412 | 1.087 | 0.040 | 5.692 |
| 05 | 11 | 140 | 1.170 | 7.800 | 0.076 | 35.549 |
| 09 | 16 | 104 | 2.994 | 25.954 | 0.121 | 44.315 |

All totals are median warm times with new preparation. The median across cases of the ratio of phase time to Hermite time was 85.5, and of Taylor time to phase time was 3.48. Phase process peaks were 32.30–32.67 MiB, including the interpreter. That small difference from the two controls is machine-specific. See [all cases, setup, evaluation, first call, RSS and errors](measurements.csv) and [the full 90 records](runs.jsonl).

All three methods passed all 99 distinct outputs on every scored first call. The largest reference-adjusted log error divided by the requested \(2^{-b}\) was below \(1.19\cdot10^{-12}\) for the phase solver, \(8.20\cdot10^{-7}\) for Hermite and \(1.77\cdot10^{-11}\) for Taylor. These conservative precision margins differ. The reference uses exact log-series coefficients by reversed integer division. It shares the rare-count truncation with Taylor. The two other derivations and the [separate checks](Audit.md) reduce that dependency.

* [General solver](phase.py) uses [the external-phase formula](../Growing.md) through the cubic term of the exponential. Its largest sum enumerates triples of interactions, including the ordinary linear and quadratic terms. Repeating those sums for every marker is costly.
* The [Hermite solver](hermite.py) uses a [recurrence error estimate](Hermite.md), a quartic expansion at each short saddle and one overlap per pair of long interactions. It avoids the repeated sums.
* The [Taylor solver](taylor.py) uses the differential recurrence for log coefficients. The [reference](reference.py) forms the original polynomial coefficients as integers before division. The [audit](Audit.md) gives both error arguments and a [separate test](audit_spot.py).

The [solver manifest](FROZEN.sha256) with SHA-256 `98272ab5859c33e8df4cdde341838ac82ab9dcd24da65c7a8febc7a0cda068d4` preceded the [independent generator](heldout/generate.py). Both that manifest and the [case hashes](heldout/SHA256SUMS) were checked before timing. The [protocol](Protocol.md) describes rerunning [the race](race.py) and [scoring](score.py) in a scratch copy. No post-comparison change to these methods was made.
