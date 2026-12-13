# A signed Gaussian control for dense derivatives

Internal derivation and toy checks. No outside review or held-out inputs.
The implementation in `hermite.py` uses a real interval matrix solve and
ordinary Wick recursion. It shares the positive tilt and determinant with
a saddle calculation. Its error estimate is on a Gaussian expectation in
the moment variables. It does not require a torus tail estimate, a Stirling
approximation or any formula for simplifying the first correction.

## 1. Interpretation and reduction

Let \(f(z)=\exp(c^Tz+z^TQz/2)\), with positive \(c\), real symmetric \(Q\),
integer \(N_i\ge2\), and \(\sum_j |Q_{ij}|N_j/(c_i c_j)\le 1/8\).
For each \(\beta\) with \(|\beta|\le2\) compute
\(\log D^N(z^\beta f)(0)\). In particular a repeated insertion means the
full monomial \(z_i^2\). The derivative in the diagonal matrix entry
\(Q_{ii}\) itself uses half of that result before taking the logarithm.

Group identical rows of \(T_{ij}=Q_{ij}/(c_i c_j)\) by exact rational comparison.
Write \(g(i)\) for the group, \(H\) for the symmetric matrix of group entries,
\(M_a=\sum_{g(i)=a}N_i,\ j_a=\sum_{g(i)=a}\beta_i\), \(D=\operatorname{diag}(M)\)
and \(d\) for the group count. With \(u_a=\sum_{g(i)=a}c_i z_i\), the exponent is
\(\sum_a u_a+u^THu/2\). The derivative is therefore
\[
 \left(\prod_i N_i^{\underline{\beta_i}} c_i^{N_i-\beta_i}\right)
 {\mathbb E}\prod_a(1+Y_a)^{M_a-j_a},
 \qquad {\mathbb E}YY^T=H.
\]
Use \(Y=LZ\) for a real standard Gaussian \(Z\) and a possibly complex
\(L\) satisfying \(LL^T=H\). The ordinary moment generating function proves the
identity with transposes throughout. No positivity of \(H\) is required.

## 2. Exact shift

Solve \(h=1+H w,\ w=M/h\) componentwise. On \([3/4,5/4]^d\) this map has
Lipschitz constant at most \(2/9\) in maximum norm and range in
\([5/6,7/6]^d\). A candidate in the box has maximum error at most twice its
fixed-point residual. Newton supplies the candidate only.

Set
\[
 R_{ab}=H_{ab}/(h_a h_b),\qquad B=D^{1/2} R D^{1/2},
 \qquad K=(I+RD)^{-1}R .
\]
The spectral radius of the symmetric \(B\) is bounded by the maximum absolute
row sum \(\lambda\) of \(RD\), which is at most \(9/50\). Diagonalize
\(B=O\operatorname{diag}(\mu)O^T\) with real orthogonal \(O\), and choose
\(L=\operatorname{diag}(h)D^{-1/2}O\operatorname{diag}(\sqrt\mu)\).
The Gaussian translation \(Z\mapsto Z+L^T w\) introduces
\(\exp(-w^THw/2-w^TLZ)\). This equality also follows by differentiating the
Gaussian moment generating function with the complex translation. The new
polynomial factor is \(\prod_a h_a^{M_a-j_a}(1+x_a)^{M_a-j_a}\), where
\(x_a=(LZ)_a/h_a\) and \(w^TLZ=\sum_a M_a x_a\).

Take \(\exp(-\sum M_a x_a^2/2)\) into the Gaussian density. In the chosen
coordinates this changes its real diagonal precision to \(1+\mu\), strictly
positive. After the real coordinate rescaling,
\[
 x=D^{-1/2}O\operatorname{diag}\!\left(\sqrt{\mu/(1+\mu)}\right) Z,
 \quad {\mathbb E}xx^T=K,
 \quad F_j(x)=\prod_a(1+x_a)^{M_a-j_a}\exp(-M_a x_a+M_a x_a^2/2).
\]
The log output is exactly
\[
 \sum_i N_i\log(c_i h_{g(i)})-\tfrac12w^T H w-\tfrac12\log\det(I+RD)
 +\sum_i\left[\log N_i^{\underline{\beta_i}}
                 -\beta_i\log(c_i h_{g(i)})\right]
 +\log {\mathbb E} F_j .
\]
The code checks that the final intervals permit the real logarithm.

## 3. Two choices for the bound

Let \(r=\|Z\|_2\). We need \(s\ge2^{36},\ 0\le\rho<1/4\) with
\[
 \sum_a M_a|x_a|^2\le\rho r^2,\qquad
 \max_a|x_a|\le u=\sqrt{\rho/s}\,r .
\]
The displayed weighted factorization gives \(s=\min M_a\) and
\(\rho=\lambda/(1-\lambda)\). A second option works with small individual
counts. Set \(n=\sum_a M_a\) and use an ordinary complex spectral factor of
the symmetric \(K\). Its squared row lengths are \((|K|)_{aa}\), where
\(|K|=(K^2)^{1/2}\). Each is bounded by
\(\sqrt{(K^2)_{aa}}=\|K_{a,:}\|_2\) by Cauchy–Schwarz. Hence one may take
\(s=n,\ \rho=n\max_a\|K_{a,:}\|_2\) whenever this passes the guard.
The expectation is unchanged under this substitution. Indeed, expanding
the exponential times the finite polynomial gives absolutely integrable
terms in sum, dominated by a polynomial in \(r\) times
\(\exp(Cr+\rho r^2/2)\) for some finite \(C\). Each polynomial expectation
depends only on \(K\) by Wick's rule. The original weighted factor always
satisfies the quadratic growth bound, even for small \(\min M_a\).

For instance if \(d\le16,\ n\max|H_{ab}|\le1/32\), then \(h\ge23/24\).
Thus \(n\max|R_{ab}|\) and \(\lambda\) are at most \(18/529\). Applying
the Neumann series in row norm to each column gives
\(n\max|K_{ab}|\le18/511\). The second choice has \(\rho\le72/511\)
regardless of population imbalance.

## 4. Taylor expansion and rigorous remainder

Use the formal series
\[
 P_j(t)=
 \exp\left(\sum_{k\ge1}\frac{(-1)^{k+1}t^k}{k+2}
                 \sum_a M_a x_a^{k+2}\right)
 \prod_a(1+t x_a)^{-j_a}.
\]
For \(\max|x_a|<1\) it gives \(F_j\) at \(t=1\).
For \(p=1,2,3\), take expectations through degree \(2p-1\).
Every odd power vanishes by parity. The code constructs the common exponential
coefficients from integer partitions, evaluates moments by pair contraction,
and attaches one or two ordinary geometric series for the markers. The
repeated-marker convolution automatically has coefficient \(k+1\) up to sign.
At fixed \(p\), the group-index enumeration costs \(O_p(d^{2p-2}+d^2)\)
arithmetic operations besides the linear algebra and input/output work.

The absolute log coefficients are bounded by \(A u^k\) with
\(A=2+\rho r^2/3\). A coefficient majorant for the exponential is
\[
 \exp(Av/(1-v))=\sum_{\ell\ge0} a_\ell(A)v^\ell,\qquad
 a_\ell(A)=\sum_{j=1}^\ell \binom{\ell-1}{j-1}A^j/j!\quad(\ell>0).
\]
Differentiating gives
\((\ell+1)a_{\ell+1}=(2\ell+A)a_\ell-(\ell-1)a_{\ell-1}\) for \(\ell\ge1\).
Consecutive ratios are bounded by \(A+2\), including \(a_1/a_0\).
On \(r\le64\), \((A+2)u\le(4+64^2/12)32/2^{18}<1/11\).
Thus the pointwise omitted part is at most \(1.1\,a_{2p}(A)u^{2p}\).

Outside, \(|1+x|^2\le\exp(2\Re x+|x|^2)\) gives
\(|F_j|\le\exp(2u+\rho r^2)\le\exp(0.26r^2)\).
The Taylor polynomial there has absolute value at most
\(\sum_{k=0}^{2p-1}((A+2)u)^k\le6r^{15}\le\exp(0.26r^2)\).
Integrating both bounds on \(r>64\) gives
\(2\exp(-0.12\cdot64^2)(1-0.76)^{-d/2}<2^{-500}\) for \(d\le64\).
Consequently a uniform absolute error on the expectation is
\[
 E_p=1.1(\rho/s)^p {\mathbb E}\!\left[r^{2p}a_{2p}(2+\rho r^2/3)\right]
       +2^{-500}.
\]
Evaluate this finite sum by
\({\mathbb E}r^{2m}=\prod_{i=0}^{m-1}(d+2i)\).
For example \(E_2<2^{-153}\) for \(s\ge2^{82}, d\le16, \rho\le1/4\).
The two admissible factorizations use the same moments, so either error
bound applies. The implementation adds the chosen radius to each expectation
before taking its log, and checks every resulting Arb radius against
\(2^{-b-3}\). A failed guard raises an error.

## 5. Checks and scope

Run `python3 -B Residue/Saddle/matrix/control/hermite_test.py`
from the project root. The test log is `hermite_test.log`. The integer
recurrence at small counts deliberately bypasses the truncation guard to
test predicted error orders. At large counts, one test sums ten terms in
the original quadratic with a scalar exponential tail. Another uses a
one-dimensional Cauchy integral on proportional positive or negative rows.
A mixed full-rank case with \(N=(2,3,2^{82}+13)\) strips the first two
labels by exact recurrence and checks the residual univariate derivatives
by the same integral.

For the integral, at order \(M-j\) take \(w=M/H,\ G=M-w\), where
\(H\) solves \(H=1+qM/H\). With \(u=x/\sqrt M\), the centered exponent is
\(w(e^{iu}-1-iu)+G(e^{2iu}-1-2iu)/2+iju\).
For all the contour toys \(0.9\le H\le1.1\), its real part is bounded
above by \(-(w-2|G|)(1-\cos u)\le-x^2/10\) on the principal interval.
Omitting \(|x|>64\) costs less than \(2^{-550}\) on the unnormalized integral.
The callback uses \(e^z-1-z=z^2\,{}_1F_1(1;3;z)/2\) to avoid subtracting
nearly equal large terms.

All tests here are internal. The method presupposes exponential quadratics,
positive singleton coefficients, and the verified small-interaction guards.
It does not address general holomorphic inputs or derivatives outside those
guards. Worst-case fourth-degree evaluation has a larger Wick cache and
more terms than the degree-two evaluation.
