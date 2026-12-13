# Mixed derivatives in the presence of cancellation

Private research, 13 December 2026. Internal review uses separate AI derivations. No external review or priority claim.

The problem is to compute the derivative at zero of an exponential of a polynomial and the derivatives of that answer with respect to coefficients. The terms in the usual factorial sum can be much larger than the answer. The method takes the logarithm about the case with linear terms only. A stationary point accounts for the part that grows with the orders. The remaining series admits two separate approximations.

* [Finite-count theorem](Theorem.md) gives a determinant bound and signed remainders through every inverse-multiplicity order. [Independent reconstruction](MeanCrit.md) gives a second, algebraic procedure. [Review](Review.md) checks the Gaussian procedure and output convention. The [exact checks](mean_crit_check.log) exercise coefficients and corrections on small counts.
* [Growing dimension and binary orders](Succinct.md) gives a deterministic approximation scheme for arbitrary lists of monomials subject to an incident strength bound. It compresses short deletion histories. See the [internal derivation](UnboundedCrit.md) and a [separate argument for dense interactions](DenseCrit.md). This is a theoretical bit-cost result, with dependence polynomial in reciprocal tolerance.
* [Earlier work on matching polynomials](BlowupPrior.md) and [comparison with algorithms on explicitly expanded graphs](UnboundedPrior.md) delimit the claims. Analytic centering, graph deletion and deterministic compression have substantial precedent. The open question of priority concerns the precise error bounds and the dependence on succinct input sizes.

## An interval calculation

Take \(f=\exp(c_1 z_1+c_2 z_2+w z_1^p z_2)\) at \(c_1=c_2=1\) and \(w=(-1+2i)/(256N^p)\), with \(p=1,2\). Compute the log of the mixed derivative of order \((N,N)\) and of its three ordinary coefficient gradients. The log is continued from zero interaction. For \(p=2,N=2^{40}\) the real part of the value log is about \(-4.16\cdot10^9\). Since the constant term of the normalized count sum is one, direct summation faces a cancellation ratio at least \(\exp(4.16\cdot10^9)\).

| Each coordinate order | Corrections through | Checks against the independent calculation |
|---|---:|---:|
| \(2^{40}\) | Third | 8 of 8 |
| \(2^{128}\) | Determinant only | 8 of 8 |
| \(2^{512}\) | Determinant only | 8 of 8 |

The [ball solver](solver.py) used \(R=2,s=1,\eta=3/4\). The original choice \(\eta=1/2\) excluded the cubic case, which requires at least \(\sqrt5/4\) with this \(R,s\). A verified fixed-point defect bounds the error of Newton's method. On the box of radius two the map at the target is Lipschitz with constant at most \(7/16\). For the determinant, every leading principal block of \(I-B\) has strictly dominant rows. The Schur pivot for row \(j\) is inside \(|z-1|<1\), since solving the preceding block against column \(j\) of \(B\) yields a vector of sup norm at most one by the row bound. Thus the sum of the principal pivot logs uses the correct branch. The implementation includes analytic truncation and rounding radii and rejects inconclusive intervals.

The [independent calculation](independent.py) uses exact integer log coefficients through degree 110 and a separate deletion bound. It includes small exact checks and gradient identities. Its 24 [intervals](independent.jsonl) were all contained in the [candidate intervals](runs.jsonl), whose maximum radius was below \(5\cdot10^{-32}\) for a requested 80 bits. See the [comparison](compare.py) and [log](compare.log). This is a targeted internal test. It supplies no speed comparison and leaves the earlier [frozen benchmark](../README.md) unchanged.

In a scratch copy, using python-flint 0.9.0 and assertions enabled, run

~~~sh
python3 solver.py > runs.jsonl
python3 independent.py
python3 compare.py
~~~

The prototype fixes the linear coefficients to one and requires positive remaining orders. It implements the high-multiplicity expansion through a configurable finite order and can reject small orders. The general approximation scheme has distinct implementation requirements.

## Numerical comparisons

See the [signed dense matrix tests](matrix/README.md) and [signed long interactions](jump/README.md) for the two separate benchmark families.
