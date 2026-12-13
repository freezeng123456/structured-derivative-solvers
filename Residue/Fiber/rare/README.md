# A congruence test at orders above 2⁵¹²

Private numerical example for the [fixed-support theorem](../Theorem.md). These tests are separate from the frozen floating-point benchmark. The initial test used an incorrect target in the second coordinate. After correcting the balance, internal review identified two additional small inputs on which the fourth gradient could not be certified. They are included here with the repair.

At the origin take the derivative of order \((8M+\delta,5M)\) of
\[
 \exp(c_1 x^6+c_2 y^4+c_3 x^2y+c_4x),\qquad
 c=(M,M,M,\rho),\quad \rho=2^{-k},\quad \delta\in\{0,1\}.
\]
Here \(M,k\ge1\) are integers. Return natural logs of that derivative and all four ordinary coefficient derivatives, plus ratios of the latter to the former. [Python](rare.py) uses python-flint 0.9.0 and assertions. Run `python3 rare.py` for the 14 [recorded inputs and intervals](rare.jsonl). The [internal review](Review.md) includes a separate [verification transcript](validation.log).

## Why scale each output separately

The fourth count must be \(2\ell+\delta\) for \(\ell\ge0\). All completions are
\[
 y=(M+\ell-4t,M+\ell-3t,M-4\ell+12t),\qquad t=y_2-y_1\in\mathbb Z.
\]
Write \(p\) for the Poisson mass with mean \(M\), zero at negative integers. Define \(P_\ell=\sum_t\prod_{i=1}^3p(y_i)\), and \(P_\ell^{(i)}\) by replacing \(y\) by \(y-e_i\). Let \(T_\ell=\rho^{2\ell}/(2\ell+\delta)!\). The derivative is
\[
 (8M+\delta)!(5M)!e^{3M}\rho^\delta Z,\qquad Z=\sum_{\ell\ge0} T_\ell P_\ell .
\]
The first three ratios are \(\sum T_\ell P_\ell^{(i)}/Z\) by Poisson size bias. For the fourth let \(m\) be the first feasible index with positive fourth count. For odd target \(m=0\). For even target \(m=\max(1,4-M)\). Indeed for \(1\le\ell<4-M\), the last and first coordinates require \(1\le t<1\). At \(m\), use \(t=1\) for \(M\le3\), zero otherwise. The fourth ratio is
\[
 \rho^{2m-1}\,\frac{\sum_{\ell\ge m} V_\ell P_\ell}{Z},
 \qquad V_\ell=\frac{\rho^{2(\ell-m)}}{(2\ell+\delta-1)!}.
\]
Thus at even targets the leading power of the fourth ratio can be five, three or one. For odd targets it is minus one.

## Certified thinning

Start at \(H=b+22\). Use stride \(r=\max(1,\lfloor\sqrt{M/(48H)}\rfloor)\) and window \(W=4(\lfloor\sqrt{MH}\rfloor+1)+4H+12r+2\). Retain multiples of \(r\) for \(t\), weight them by \(r\), and impose \(|y_3-M|\le W\), \(\ell\le \max(1,m)+\lceil H/k\rceil\).

* A nonzero residue character has angle \(\theta=2\pi j/r\). The two balance equations give Fourier phases \(z=A^T u+(-1,1,0)\theta\), with columns of \(A\) equal to the three common monomial exponents. Then \((-4,-3,12)\cdot z=\theta\). The triangle inequality on the unit circle and Cauchy give \(169\sum_i(1-\cos z_i)\ge1-\cos\theta\). Reserve half of the Poisson damping for the first two phases. Their normalized integral is at most \(\pi/(4M)\), using \(1-\cos x\ge2x^2/\pi^2\) on the principal interval. The other half supplies at least \(H\min(j,r-j)^2\) in the negative exponent. The sum over nonzero characters costs less than \(3e^{-H}\pi/(4M)\). Shifting by a unit vector changes only the constant phase.
* Each excluded third count has a block of \(12r\) integers starting at it toward the mode. These blocks are disjoint and outside the radius \(4\sqrt{MH}+4H\), also after a unit shift. Monotonicity bounds the stride-weighted omitted mass by one twelfth of the ordinary two-sided Poisson tail, at most \(2e^{-H}/12\) by Chernoff. The first two masses contribute at most \(\pi/(8M)\) by the same integral estimate using full damping. This pivot bound also bounds each exact slice by summing the distinct third counts.
* Each rare weight sequence sums to at most \(4/3\) and its omitted part to at most \((4/3)e^{-H}\) by geometric decay. Hence each of the five normalized sums has absolute error below \(6e^{-H}/M\). The code adds \(20e^{-H}/M\) to each radius before forming ratios and logs.

The code accepts only strictly positive enclosures with all five log radii below \(2^{-b-2}\). It doubles \(H\) on failure and can raise after five attempts. The interval test certifies returned answers. A uniform five-attempt limit for Arb has not been proved.

At \(b=80\), exact enumeration independently confirmed the eight small inputs. A separate local Fourier expansion with a remainder bound confirmed all 30 large-case log intervals. All six large cases used 1,419 retained points. For \(M=2^{512},k=10000\), increasing the first order by one changed the fourth ratio from about \(5.0124\cdot10^{-3011}\) to \(1.9951\cdot10^{3010}\). The count of retained points excludes precision-dependent arithmetic.
