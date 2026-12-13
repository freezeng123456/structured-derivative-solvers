# Private internal audit of the saddle estimate

Reviewed [Theorem.md](Theorem.md), 13 December 2026. I found no failing identity in (1)–(8) for the stated positive integer orders and integer scaling. The uniformity needed to compare coefficients is local in the activities with the orders held fixed. The bit claim should explicitly specify input encoding, margins, and the error convention for complex output. This audit has no bearing on priority or ordinary machine precision.

## The finite product and its sign

Fix the distinguished edge before expanding the reciprocal deletion ratios. An incident edge contributes
\[
 -\frac{k x_a a!}{(kN)^a}\prod_j {kN_j-h_j-\delta_{ij}\choose a_j-\delta_{ij}}.
\]
The uncancelled root factor is \(-a_i x_a/N_i\). Differentiating the matching sum instead gives \(-k\) times the product in (7). The factor \(k\) stays outside Euler's degree inversion. Thus a product coefficient \((-1)^j E_j\) contributes with sign \((-1)^{j-1}\) and scale \(k^{1-j}\).

Order all factors so a parent and earlier slots of its edge precede each descendant. Every root deletion in a history has a factor in the preceding product, including the initial distinguished product. Separate powers in the geometric expansion reuse the history. They need not represent disjoint choices. For a factor with \(b_i>kN_i\), the preceding slots along its own history have already traversed \(0,\ldots,kN_i\) in color \(i\). Hence that factor follows a zero. Every prefix product is in \([0,1]\). This uses integer capacity. For arbitrary positive real scaling the assertion would need a new hypothesis.

Right-to-left expansion stops at the \((p+1)\)-st selection. The unexpanded portion is a prefix, so the signed remainder is between \(0\) and \(u^{p+1}E_{p+1}\) even for impossible edges. The common minus sign and multiplier \(k\) turn this into the claimed sign \((-1)^p\) and bound \(k^{-p}L_{p+1}\).

At degree \(h\) the number of factors is at most \(D+(h-1)(D-1)\). Slot \(j\) has at most \(j-1\) previous deletions. In particular
\[
 E_1\le \binom{1+(D-1)h}{2}/m\le D(D-1)h^2/(2m).
\]
This independently gives the advertised improvement of (3). The [companion derivation](MeanCrit.md) became available after the argument below was reconstructed.

## An elementary determinant proof

The determinant identification can be separated entirely from the Gaussian computation. Let \(n\) denote the deletion vector, \(A=\operatorname{diag}(N)\), and put
\[
 Y_i(n)=(1-u n_i/N_i)P_i(n),\qquad
 T_i(n)=-[u]Y_i(n)/r_i .
\]
Extracting the linear coefficient in (6) gives
\[
 T_i(n)=n_i/N_i+
 \sum_a \frac{a_i x_a r^a}{N_i}
 \sum_\ell T_{j_\ell}\left(n+e_i+\sum_{t<\ell}e_{j_t}\right).
\]
This equation uniquely determines formal series by activity degree for all \(n\). Define
\[
 H=A(I-B),\quad W=H^{-1},\quad
 Q_a=\tfrac12\left(a^\top W a-\sum_i a_i W_{ii}\right),\quad
 d_0=W\sum_a a x_a r^a Q_a .
\]
Then \(T(n)=Wn+d_0\). Indeed the linear coefficient satisfies \((I-B)W=A^{-1}\). The shifts in the constant part sum one entry of \(W\) for each unordered pair of distinct slots of the edge, including the root slot. As \(H\) is symmetric, this sum is \(Q_a\) for every ordering. Consequently \((I-B)d_0=A^{-1}\sum_a a x_a r^a Q_a\).

Now (7) gives \(\partial_{x_a}L_1=r^a(Q_a+a^\top d_0)\). Differentiating the saddle equation yields \(\partial_{x_a}\log r=W a r^a\). Since
\[
 H=A-\sum_b x_b r^b(bb^\top-\operatorname{diag} b),
\]
Jacobi's determinant formula gives
\[
 \partial_{x_a}[-\tfrac12\log\det(I-B)]
 =\sum_b Q_b\,\partial_{x_a}(x_b r^b)
 =r^a(Q_a+a^\top d_0).
\]
Both series vanish at zero. This proves the determinant assertion formally and suffices for (1)–(5). For higher orders the same linear operator acts on the unknown \([u^j]Y_i(n)/r_i\). The forcing is polynomial in \(n\) of degree at most \(j\) by induction. Translation preserves top homogeneous parts, so descending in degree solves each coefficient with \(I-B\). This gives an independent way to check gradients of the higher corrections.

## Gaussian comparison

Cauchy integration permits complex \(r_i\) close to one, since the contour merely starts at a rotated point. The extracted factor is \(e^{kS}\) with the branch at zero. The negative Hessian equals \(H\) above. At \(x=0\), \(\Re\Phi_0\le-2m\|\theta\|^2/\pi^2\) on the whole cube. The perturbation is \(O(\|x\|\|\theta\|^2)\) there by stationarity and bounded second derivatives for fixed data. Restrict the activities to a sufficiently small closed polydisk. After scaling, the Gaussian tail and the true tail beyond \(k^{1/12}\) are exponentially small in \(k^{1/6}\). Inside the cutoff, \(v\|Y\|^3\le k^{-1/4}\). Taylor expansion of the perturbation followed by its exponential gives an integrated remainder \(O_l(v^{l+1})\), uniformly on that polydisk. Wick moments with complex \(H\) follow by local analytic continuation from real positive definite matrices.

The leading determinant ratio stays near one, so for sufficiently large \(k\) there is a common analytic log near one. Odd powers vanish by parity. Subtraction of \(\log G_0\) is necessary because coefficient normalization divides by the zero-activity integral. Cauchy's formula gives the same asymptotics coefficient by coefficient, each of which after subtracting \(kS\) is an exact finite polynomial in \(1/k\). Uniqueness proves (8). Neither a growing-order Gaussian expansion nor a global complex saddle assumption enters (5).

## Uniformity and shifted targets

The fixed-point argument simplifies on the entire complex box. For \(|y|\le R|x|\), \(F_i(z)=1+\sum_a a_i y_a z^a/N_i\) maps \(\|z\|_\infty\le q\) into itself and
\[
 \sup_{\|z\|_\infty\le q}\|DF(z)\|_\infty
 \le (s+\eta)/q<1 .
\]
This gives uniform convergence at the stated geometric rate. The reciprocal formula bounds the denominator perturbation by \(s/q\le1/2\). Absolute convergence at the positive endpoint and the trace bound justify exponentiating (2) there by continuity. For (8), continuation on every smaller polydisk suffices. Evaluating (3) against \(R^{-h}\) only uses the maximum over positive real \(h\), so (5) remains valid when the maximizer falls below one.

For differentiation in a raw polynomial coefficient \(w_a\), multiply the derivative at \(N-a\) by \((N)_a\). Recompute the activities using the smaller target and the original raw coefficients. In a nonzero row summand \(a_i\ge1\), so its order dependence is the monotone monomial \(N^{a-e_i}\). Drop zero coordinates and terms using them. The all-zero target returns the constant exponential. A negative target gives exact zero. Relative error for a single shifted derivative does not imply relative error for a linear combination. Differentiating a scaled activity at fixed \(N\) also requires the chain factor.

## Bit claim

Use Gaussian rational input of total bit length \(L\), fixed support and degree, a promise of fixed \(R>1\) and \(\eta<1\), and complex norm-relative output with two dyadic mantissas sharing a signed binary exponent. With \(K=O(b+1)\), one obtains \(2^{-b}\) relative accuracy in polynomial bit cost.

For the exact degree calculation take \(\Lambda=\prod_i N_i^D\prod_a\operatorname{den}(x_a)\) using a common integer denominator of each real and imaginary pair. At degree \(h\), the denominator of the matching sum divides \(h!\Lambda^h\). For its logarithm one may multiply by \(\operatorname{lcm}(1,\dots,h)\), since the product of factorials of a composition divides \(h!\). The recurrence for \(r\) needs only \(\Lambda^h\), and integrating the saddle derivative costs an extra \(h\). The unsigned matching sum at degree \(h\) is at most \((\sum_a|x_a|)^h/h!\). The formal log uses at most \(2^{h-1}\) compositions. The positive fixed-point majorant bounds the coefficients of \(r\). Thus reduced numerators and denominators have polynomial bit length.

For evaluation at \(x\), the image of the box has radius at most \(1+s/R\), strictly inside \(q\). Evaluate each fixed-degree update exactly on dyadic inputs, then truncate real and imaginary parts toward zero. This preserves the box. Local error at most \(\delta\) accumulates to at most \(\delta q/(1-\eta)\). Logs of \(r_i\) follow from the reciprocal series. Absolute log precision needs \(O(b+L+1)\) bits for fixed margins because all multipliers have at most \(O(L+1)\) bits.

For a nonzero complex linear coefficient, rotate by a fourth root of unity and scale by a binary power into modulus \([1/2,1]\) and argument \([-\pi/4,\pi/4]\). The resulting \(z\) satisfies \(|1-z|\le\sqrt{2-\sqrt2}<1\), giving a geometric log series. Keep the integer rotation modulo four. For the final exponential choose rounded quotients from approximations to the real log divided by \(\log2\) and the phase divided by \(2\pi\). The quotients need only leave bounded remainders. Compute the constants with \(O(L+1)\) extra bits, for example by the log series and Machin's arctangent formula. Taylor expansion of the bounded remainder and output rounding complete the algorithm. Allow a fixed number of guard bits for the log-to-relative conversion.

For the alternative Gaussian method, each power \(v^j\) has total moment degree at most \(3j\). Memoizing contractions on multi-indices uses at most \(\binom{d+6(p-1)}{d}\) moment states. This supports the stated arithmetic cost with either \(p\) or \(d\) fixed. The truncation certificate by itself does not certify roundoff in the computed moments.
