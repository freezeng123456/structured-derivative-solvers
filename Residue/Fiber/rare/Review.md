# Internal audit of [rare.py](rare.py)

**Verdict.** Returned log intervals are justified at both targets for integer \(M,k\ge1\). The five-retry limit gives no general termination proof. [Independent checks](validation.log) confirm all 70 logs at 80 bits, using exact enumeration for eight rows and Fourier expansion with bounded remainder for six.

For \(y_4=2\ell+\delta\), elimination gives exactly the coded counts with \(t=y_2-y_1\). Even targets require \(\ell>0\) for derivative four. If \(1\le\ell<4-M\), nonnegativity forces \(1\le t<1\). At \(m=\max(1,4-M)\), use \(t=1\) for \(M\le3\), otherwise zero. Odd targets admit \(m=t=0\). After removing \((8M+\delta)!(5M)!e^{3M}\rho^\delta\), differentiating gives residual weight \(\rho^{2(\ell-m)}/(2\ell+\delta-1)!\) and score multiplier \(\rho^{2m-1}\). This repairs the original failures at \((1,1024,0),(2,4096,0)\).

Poisson size bias absorbs \(y_i/M\) by shifting one count. Each slice costs at most \(1/M\) by bounding both pivot masses. Rare weights sum to at most \(4/3\), omitted weights to \((4/3)e^{-H}\) by geometric decay.

For stride \(h>1\), character \(\theta=2\pi j/h\) gives phases \(z=A^Tu+(-1,1,0)\theta\) with \(A=[(6,0)^T,(0,4)^T,(2,1)^T]\). Since \((-4,-3,12)\cdot z=\theta\), chord subadditivity and Cauchy give \(169\sum(1-\cos z_i)\ge1-\cos\theta\). Half-damping on independent pivots integrates to at most \(\pi/(4M)\) by Gaussian comparison. Remaining aliases sum to at most \(2\sum_{j\ge1}e^{-384Hj^2/338}<3e^{-H}\).

Each excluded third count claims \(12h\) disjoint integers starting at that count and moving toward the mode. Even shifted, deviations exceed \(4\sqrt{MH}+4H\). Poisson monotonicity and Chernoff bound the stride-weighted tail by \(2e^{-H}/12\) before pivots. Combined error is below \(6e^{-H}/M\), within the coded \(20e^{-H}/M\).
