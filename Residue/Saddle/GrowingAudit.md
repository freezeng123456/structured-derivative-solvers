# Independent internal audit of the signed saddle expansion

I checked the version of [Growing.md](Growing.md) whose SHA-256 starts with `79218125f8783ccb` and [GaussianCrit.md](GaussianCrit.md) starting with `c04643fa85d91738`. This is a private mathematical check, with no external review or benchmark.

**Verdict.** I found no missing lemma in (2) under the two row bounds and the residual convention. Keeping the entire linear phase gives the same absolute estimate for all markers at once. A separate positivity estimate below covers a larger relative window. Farther away, there are examples of a wrong sign in the approximation, a negative true coefficient, and a zero true coefficient.

## Reduction and constants

Write \(\mu=\sum_a\lambda_a a\), \(h=b+\mu-N\), \(\tau=M\rho\), \(z=h^\top B^{-1}h\), and \(L=h\cdot\Theta\). Denote by \(H_0=U+i\phi\) the nonlinear expression with the linear shift removed, even when \(\mu\ne N\). Centering the exponent gives \(H_0+iL-\Theta^\top B\Theta/2\). Fourier inversion yields the original \(N!\), and \(w^{b-N}\) uses the true marker. Differentiation of the original exponential multiplies by the marked monomial, including repeated coefficient partials. There is no differentiation of the chosen tilt. If \(b_i>N_i\), the marked coefficient is zero by support. Such a marker cannot accidentally meet the small-\(z\) test in (2). Indeed \(\mu_i\ge\delta N_i\), so \(z\ge h_i^2/(KN_i)\ge\delta^2 N_i/K\ge1/\tau\).

1. **Signed damping.** Write \(g(t)=1-\cos t\). A negative singleton is impossible. Each negative nonsingleton can be paired with its allotted singleton terms to yield \(|\lambda_a|(l_a\sum_i a_i g(\theta_i)-g(a\cdot\theta))\). Telescoping \(l_a\) factors and squaring proves nonnegativity. The unscaled Hessian is \(|\lambda_a|(l_a\operatorname{diag}(a)-aa^\top)\succeq0\). The residual singleton terms contribute at least \(\delta I\) in the scaled Hessian. Cauchy–Schwarz and the row bounds give \(A\preceq KI\). The signed fourth-order Taylor bound follows from \(|a\cdot\theta|^4\le l_a^3\sum_i a_i\theta_i^4\). After retaining only the brackets supported on good coordinates, recombining the singleton coefficients leaves each in the interval between its reserve and its original rate. Thus the identical quartic majorant applies on every good block.
2. **Dimension-free moments.** With \(x=T\theta\), Cauchy–Schwarz gives
   \[
   |\partial_{x_i}\phi|^2\le
   \frac{\sum_a|\lambda_a|a_i l_a}{4N_i}
   \sum_a |\lambda_a|a_i l_a^{-1}|a\cdot\theta|^4.
   \]
   Summing removes \(l_a^{-1}\). This proves the gradient estimate without a dimension or degree factor. It applies verbatim to \(\phi_3=-\sum_a\lambda_a(a\cdot\Theta)^3/6\). For \(s\ge2\), the gradient norm has \(L^s\) norm at most \(Ks\sqrt\rho/\delta\) by Minkowski on the sum of fourth powers and \(\|X_i\|_{2s}\le\sqrt{2s/\delta}\). Rotation through \(\pi/2\) with an independent copy yields \(\|\phi\|_s\le(\pi/2)s^{3/2}\sqrt\tau\). For the original statement, put \(V=\tau+z\). Then
   \[
   \|H_0+iL\|_{4p}\le p^{3/2}\sqrt V
   \left[\tfrac{32}3\sqrt{pV}+8(1+\pi/2)\right]<32p^{3/2}\sqrt V.
   \]
   The stated smallness hypothesis is enough. No degree-dependent derivative estimate enters.
3. **Central error.** The linear tangent extension of \(x_i^4\) is convex and bounded by \(2r^2N_i x_i^2\). With \(r^2=3\delta/(2K)\) the extended \(2Q\) is at most \(\delta\|x\|^2/4\). Raise the covariance to \(\delta^{-1}I\) and apply conditional Jensen. The resulting one-dimensional moments equal \(\mathbb E[Y^4e^{\delta Y^2/4}]=3\cdot2^{5/2}/\delta^2\), so \(\mathbb E[\mathbf1_{\mathcal B}e^{2Q}]\le e^{\sqrt2\tau}\). The complex remainder satisfies \(|R_{2p}|\le e^Q|H_0+iL|^{2p}/(2p)!\) on the box. Cauchy–Schwarz and \((2p)!\ge(2p/e)^{2p}\) give the claimed central estimate, at most \((1892pV)^p\).
4. **Gaussian tail.** Each marginal has variance at most \(1/\delta\) in scaled coordinates, and \(\delta r^2\ge1/M\). Split the exponent in half, use \(N_i/M\ge1/V\) and \(u e^{-u}\le1/e\) to obtain \((8/e)V e^{-1/(4V)}\) for the outside probability. The square root multiplied by the polynomial norm bound is at most \(e^{-1/(10V)}\), since \(32(pV)^{3/2}\le0.000032<1/8-1/10\).
5. **Torus tail.** Every deleted positive term or bracket has positive semidefinite unscaled Hessian at zero of trace at most \(|\lambda_a|l_a^2\). An incident monomial has \(\sum_{j\in J}a_j\ge1\). Summation and scaling cost at most \(K\sum_{j\in J}N_j/N_{\min}\) in trace, valid also for unequal orders. With \(P=A_{GG}-A_*\), the determinant factors satisfy
   \[
   \frac{\det A}{\det A_{GG}}\le K^{|J|},\qquad
   \log\frac{\det A_{GG}}{\det A_*}\le\operatorname{tr}P/\delta.
   \]
   Empty blocks have determinant one. The bad-coordinate integral uses half of \(2\delta x_j^2/\pi^2\) for the cutoff and the other half for integration. The resulting determinant penalty costs \(K/(2\delta N_{\min})\le 10^{-4}\delta^2/(2K)\), below \(\alpha=3\delta^2/(4\pi^2 K)\). Also \(\alpha M\ge3/(4\pi^2)>1/14\), \(D_0/(\alpha M)\le4\pi^3/(3\sqrt2)<30\). Consequently \(S=\sum_iD_0e^{-\alpha N_i}\le (60/e)V e^{-1/(28V)}\), and \(e^{2V}(e^S-1)\le50V e^{-1/(28V)}\).
6. **Combination.** The two tails sum to at most \(2e^{-1/(28V)}\le2(28pV/e)^p\). The central bound plus these terms is below \((2500pV)^p\). At \(p=1\), symmetry and \(\mathbb E Q\le\tau/8\) give \(I_b\ge1-\tau/8-2500V>1/2\). Every input admissible at higher order is admissible at order one.

## External linear phase and a relative window

Define
\[
 J^{\rm ext}_{b,p}=\sum_{k=0}^{2p-1}\frac1{k!}\mathbb E\left[e^{iL}H_0^k\right].
\]
The proof above applies to \(H_0\) alone with \(V=\tau\), because the external factor has modulus one at every real integration point. Hence, simultaneously for all real shifts,
\[
 |I_b-J^{\rm ext}_{b,p}|\le(2500p\tau)^p\quad(p\tau\le10^{-4}).
\]
For nonintegral shifts, this is an estimate on the defining integral. The coefficient identity uses integral markers only.

For \(\tau\le10^{-4}\), let \(\chi=e^{-z/2}\). I get the separate bound
\[
 |I_b-\chi|\le\frac54\tau+\chi\sqrt{\frac{3\tau}4\left(z+\frac{z^3}6\right)}. \tag{A}
\]
Indeed \(|\phi-\phi_3|\le Q\) globally by Taylor's theorem through degree three. On the box,
\[
 |e^{U+i\phi}-1-i\phi_3|\le e^Q-1+\phi^2/2+Q.
\]
The tangent argument with \(Q\) in place of \(2Q\) gives \(\mathbb E[\mathbf1_{\mathcal B}(e^Q-1)]\le e^{\tau/\sqrt2}-1\). Apply Gaussian Poincaré as in GaussianCrit §3 to each odd phase, obtaining \(\mathbb E\phi^2,\mathbb E\phi_3^2\le3\tau/4\). Thus the central error is at most \((e^{\tau/\sqrt2}-1)+3\tau/8+\tau/8\). The Gaussian tail of \(1+i\phi_3\) costs at most \(\sqrt{(1+3\tau/4)(8/e)\tau}e^{-1/(8\tau)}\) by Cauchy–Schwarz. This and the torus tail from step 5 total less than \(0.001\tau\) on the stated interval. It follows that \(|I_b-\mathbb E[e^{iL}(1+i\phi_3)]|\le5\tau/4\).

If \(z=0\) the cubic term averages to zero. Otherwise condition on \(W=L/\sqrt z\). Writing \(\Theta\) as a multiple of \(W\) plus an independent centered Gaussian shows that \(\mathbb E[\phi_3\mid W]\) lies in the span of \(W,(W^3-3W)/\sqrt6\). These are orthonormal and have inner products with \(\sin L\) equal to \(\chi\sqrt z,-\chi z^{3/2}/\sqrt6\), respectively, by the Gaussian characteristic function. The cosine term vanishes by oddness. Cauchy–Schwarz proves (A).

In particular \(z\le15\) and \(\tau\le10^{-4}\) imply \(I_b\ge\chi/2\), since \((5/4)10^{-4}e^{15/2}+\sqrt{(3\cdot10^{-4}/4)(15+15^3/6)}<0.435\). The resulting relative bound for the external approximation is \(2e^{z/2}(2500p\tau)^p\). A relative guarantee at other shifts can be certified from a computed center \(J_*\) with absolute normalized error budget \(E=(2500p\tau)^p+E_{\rm arithmetic}\). If \(|J_*|>E\), divide by \(|J_*|-E\) to bound relative error. Handle prefactor arithmetic separately. A failed test is inconclusive.

## Finite evaluation

In (3), use \(s+v(b-N)\) with \(s=\sum_j a_j\) for the original algorithm, and \(s+h-v\mu\) for the external version. The remaining quadratic exponent is \(-(1-v)\Theta^\top B\Theta/2\). For complex \(|v|<1\) the integrals and interaction series are locally dominated by a Gaussian times an exponential of linear growth, with a finite constant from the absolute rates. The Gaussian formula holds by analytic continuation from real \(v\). Multisets with multiplicities \(n_a\) carry factor \(\prod_a\lambda_a^{n_a}/n_a!\). Only the first \(2p\) Taylor coefficients of each summand are needed.

After extracting \(e^{-\|s\|_*^2/2}\), or \(e^{-\|s+h\|_*^2/2}\) externally, the remaining coefficients are rational for rational rates. At fixed \(p\) the multiset count and rational bit lengths are polynomial, including binary exponents and orders. Budget absolute errors against the sum of absolute rational weights. A large negative exponent can be discarded with a certified absolute threshold. The external constant exponential depends on the marker, so only the matrix, Gram data and tuple data are automatically common. A certified bit bound assumes explicitly supplied rational rates and tilt or sufficiently accurate accessible enclosures. A succinct description \(c_a w^a\) does not automatically give a polynomial-length exact rational rate when degrees are binary. The statement is about truncation and scaled evaluation at fixed \(p\), without a claim of stable double precision or polynomial cost for variable \(p\).

## Obstructions outside the relative window

**Wrong sign for the external approximation even at positive rates.** In one dimension put \(w=1,\lambda_1=N,b=N\). Then \(I_N=\sqrt{2\pi N}e^{-N}>0\). With \(q=2p-1\) the generating function through degree \(q\) is
\[
 e^{-N/2}(1-v)^{-1/2}e^{-Nv/2}
 \sum_{l=0}^{q}\frac{(vN/e)^l}{l!}
 e^{-l^2/(2N(1-v))}.
\]
For fixed \(p\), after removing \(e^{-N/2}\), the coefficient of \(v^j\) has leading term \(N^j(e^{-1}-1/2)^j/j!\) with error \(O_p(N^{j-1})\). This follows by expanding the last exponential, which is \(1+O_p(1/N)\) coefficientwise through degree \(q\). Summation through odd \(q\) gives a negative result for all large \(N\). The absolute guarantee remains valid.

**Negative or zero true coefficient with exact balance.** Take \(N=(n,n)\), \(w=(1,1)\), and
\[
 \lambda_{10}=n(1/2+2t),\quad \lambda_{01}=\lambda_{11}=n/2,\quad
 \lambda_{20}=-tn,\qquad 0\le t\le1/8.
\]
The mean is \(N\). The singleton reserves are \(n(1/2-2t),n/2\) and the fourth rows are bounded by \(7n\). Thus \(\delta=1/4,K=7,\tau=6272/n\) work uniformly. At marker \(b=(n-j,n)\), the sign is that of \(C_j=[x^j]\exp(n(1/2+2t)x-tnx^2)\). At \(t=1/8\), while the coefficients are positive their ratios satisfy
\[
 R_j=\frac{C_j}{C_{j-1}}=\frac{n}{j}\left(\frac34-\frac1{4R_{j-1}}\right).
\]
From \(j\ge3n/4\) onward they are at most one and satisfy \(R_j\le1-1/(3R_{j-1})\le R_{j-1}-(2/\sqrt3-1)\). For large \(n\) some coefficient is therefore nonpositive before index \(n\). A first zero forces the next coefficient negative. At \(t=0\) the same coefficient is positive, so continuity gives a zero for an intermediate \(t\). No uniform positive lower bound is possible, even with arbitrarily small \(\tau\).

## Sharp leading logarithmic threshold for positivity

The bound (A) implies that for every fixed \(0<\varepsilon<2\),
\[
 \frac{I_b}{e^{-z/2}}=1+o(1)
 \quad\text{uniformly when }\tau\to0,\quad
 z\le(2-\varepsilon)\log(1/\tau).
\]
Indeed the additive term after division is at most \((5/4)\tau^{\varepsilon/2}\), and the cubic term is \(O(\sqrt\tau\log^{3/2}(1/\tau))\).

**Converse under the same row assumptions.** For any fixed \(c>2\) there are exactly balanced signed inputs in dimension two with \(z\sim c\log(1/\tau)\) and \(I_b<0\). A second sequence has \(I_b=0\). Both can use markers indexing listed coefficient gradients.

**Construction.** Pick a fixed \(q\in(0,1)\) with \(q^2 c>2\), and write \(a=1-q\), \(D=1-q^2\). As \(n\) tends to infinity through integers, round \(m=\sqrt{cDn\log n}\) and then \(r=qm\) to the nearest integers. Use \(N=(n,n)\), \(w=(1,1)\), \(b=(0,m)\), and
\[
 \lambda_{10}=an+rt,\quad \lambda_{01}=an,\quad
 \lambda_{11}=qn,\quad \lambda_{r,0}=-t,\qquad 0\le t\le n/r^4.
\]
The means are exactly \(n,n\). The first singleton reserve is \(an-tr(r-1)\ge an-n/r^2\) and its fourth row is \(an+rt+8qn+t r^4\le10n\). The second row satisfies the same bounds. Thus \(\delta=a/2,K=10\) work for all large \(n\), and \(\tau=2M/n\). With \(u=tr(r-1)/n\le1/r^2\),
\[
 B=n\begin{pmatrix}1-u&q\\q&1\end{pmatrix},\qquad
 z=\frac{m^2}{n}\frac{1-u}{D-u}\sim c\log(1/\tau)
\]
uniformly in \(t\).

**Sign.** Set \(s=n-m\) and let \(X\) be the sum of independent \(\operatorname{Bin}(s,q)\) and \(\operatorname{Pois}(an+rt)\) variables. First extract \(y^s\) from the exponential, leaving
\[
 \frac{n^s}{s!}(a+qx)^s e^{(an+rt)x-tx^r}.
\]
The sign of its coefficient of \(x^n\) is the sign of
\[
 \sum_{l\ge0}\frac{(-t)^l}{l!}\Pr(X=n-lr).
\]
At \(t=n/r^4\asymp 1/(n\log^2 n)\), the term with \(l=1\) dominates. To verify this, the maximum mass of the Poisson variable is \(O(n^{-1/2})\) by Stirling, and convolution preserves the upper bound. Hence the sum from \(l=2\) onward is \(O(t^2 n^{-1/2})\). Also \(\mathbb E X=n-qm+rt=n-r+O(1)\), so \(\Pr(X=n-r)\gtrsim n^{-1/2}\). Indeed with probability at least \(3/4\) the binomial variable lies within \(\sqrt n\) of its mean by Chebyshev. For every such value the required Poisson index lies within \(\sqrt n+O(1)\) of its mean, where Stirling gives the asserted uniform lower bound. Constants here can depend on \(q,c\).

For the remaining mass at \(n\), set \(F(v)=\log\mathbb E e^{vX}\), \(\Delta=n-\mathbb E X=qm-rt\), \(\sigma^2=\operatorname{Var}X=Dn+O(m)\), and \(v=\Delta/\sigma^2\). Exponential tilting by \(v\) preserves independence and changes the Poisson mean to \((an+rt)e^v\), so the tilted point mass remains \(O(n^{-1/2})\). Since
\[
 F(v)=s\log(a+qe^v)+(an+rt)(e^v-1),
\]
its third derivative is \(O(n)\) near zero. It follows that
\[
 \Pr(X=n)\le O(n^{-1/2})
 \exp\left(-\frac{\Delta^2}{2\sigma^2}+O(nv^3)\right)
 =O(n^{-1/2})n^{-q^2 c/2+o(1)}=o(t n^{-1/2}).
\]
The coefficient is strictly negative. At \(t=0\) it is strictly positive. Continuity provides a zero for intermediate \(t\).

To make \(b\) itself an interaction, add a rate \(\eta>0\) at \((0,m)\) and subtract \(m\eta\) from \(\lambda_{01}\). For each fixed large \(n\), choose \(\eta<n^{-4}\) small enough by continuity to preserve both strict endpoint signs. The mean is unchanged, the second fourth row increases by at most \(m^4\eta=o(1)\), and \(B_{22}\) changes by \(m(m-1)\eta=o(1)\). Thus the same \(\delta,K\) and limiting estimate for \(z\) hold, and the intermediate zero persists. The derivative with respect to the added coefficient is the desired marked output with all other coefficients fixed.

This proves sharpness of the leading constant for a uniform positivity window over the stated class, allowing the fixed constants \(\delta,K\) to depend on \(c\). The claim does not determine the lower-order transition scale or rule out relative approximations on individual far markers.
