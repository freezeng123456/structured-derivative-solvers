# Reciprocal binomials and convex pieces

Private internal review, 13 December 2026. I found no failure in the [832-factor reduction](WeightHardness.md). Two refinements below give a shorter proof and an unconditional obstruction for the convex partition method. Neither establishes hardness for ordinary multinomial products.

## Audit

[Manders and Adleman, Theorem 1, §2](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1976/Archive/ERL-m-615.pdf#page=9) specify binary encoding and natural-number solutions, with parameters in \(\omega\). See also the [published paper](https://doi.org/10.1016/0022-0000(78)90044-2). The proof also works with the strictly positive convention by starting both intervals at 1 and rejecting empty boxes. Zero coefficients reduce to divisibility or an exact square test. For a full-dimensional rectangle one may decide \(b>c\) directly, since then \(y=0\).

In the original argument the leading polarization coefficients in degrees \(4,3,2\) are \(48,-6,2\), including repeated forms. The summed error bound is \(1344/4096<1\), and multiplicities give \(128+512+192=832\) signed factors. For input bit length \(L\), \(B\) is the bit length of \((c+1)^2\), and \(U,M,M^k\) and all affine coefficients have \(O(L)\) bits. Reversing the second interval gives \(z=(c\bmod b)+by\), with nonnegative coefficients throughout. The reduction only writes arguments. It never evaluates a factorial. With the stated log error a relative \(1/2\) answer is at least \(1/(2e)>1/8\) on yes inputs and at most \((3/2)2^B e^{1-48B}<1/8\) otherwise. Comparison works with a normalized dyadic mantissa and signed binary exponent. Indeed \(W(0,0)\ge e^{-48Bc^2-1}\) in the original coordinates and \(Z\le 2^B e\), so a constant-precision exponent needs \(O(L)\) bits.

## A direct proof with seven binomials and seven reciprocals

Keep the source box and \(B,z\) from the original proof. Put \(V=96(B+1)(a+1)(c+1)\), \(M=64V^5\). For \(k=2,3,4\), let \(N=M^k\), \(t_i=M^{k-1}u_i\), \(\Delta_t f(n)=f(n+t)-f(n)\), and
\[
H_k(u_1,\ldots,u_k)=
\left.\Delta_{t_2}\cdots\Delta_{t_k}\log\binom{n+t_1}{t_1}\right|_{n=N}.
\]
Expanding uses \(2^{k-1}\) binomial logarithms with equal numbers of each sign. Every lower argument is \(t_1\) and every upper argument is \(N+t_1+\sum_{i\in S}t_i\). For \(0\le u_i\le V\), expand the logarithm as a sum of \(\log(n+j)\) for \(1\le j\le t_1\) minus a constant. The differences kill the constant and give
\[
H_k=(-1)^k(k-2)!\sum_{j=1}^{t_1}
\int_{\prod_{i=2}^k[0,t_i]}(N+j+\textstyle\sum_{i=2}^k s_i)^{1-k}\,ds.
\]
Replacing the integrand by \(N^{1-k}\) yields \((-1)^k(k-2)!\prod_i u_i\). The absolute error is at most \(k!V^{k+1}/M\) since \(0\le(j+\sum s_i)/N\le kV/M\). Vanishing steps give zero exactly. Taking
\[
\log W=-H_4(24Bax,x,ax,x)-H_3(96Bax,x,z)-H_2(48Bz,z)
\]
gives \(|\log W+48B(ax^2-z)^2|\le 32V^5/M=1/2\). The same size and gap arguments apply. Each factor is separately balanced as a factorial ratio.

## Why convex partitioning fails

Take \(a=b=1,\ c=4n^2\) and reverse \(y\), so \(z=y\). For either construction, \(f=-\log W\) is at most 1 at \(U_i=(2i,4i^2)\), \(0\le i\le n\). The midpoint of \(U_i,U_j\) is integral with \(f\ge48B(i-j)^4-1\). On a convex piece containing both endpoints, a convex surrogate within \(E\) of \(f\) at lattice points forces \(48B(i-j)^4-1\le 1+2E\) by midpoint convexity. Thus each piece contains at most
\[
1+\big((E+1)/(24B)\big)^{1/4}
\]
of these \(n+1\) points. The encoding has length \(O(\log n)\). Polynomial additive error therefore requires exponentially many convex pieces, even allowing overlaps. This also rules out the [two-stage approximation](WeightConvex.md) on such a cover, by adding the two errors. The obstruction concerns piecewise approximation of this weight itself. It does not address alternative transformations or auxiliary variables.
