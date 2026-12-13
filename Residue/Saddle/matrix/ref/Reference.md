# Independent log reference

Run `python3 -B Residue/Saddle/matrix/ref/toy_check.py` from the workspace root. The module `reference.py` exposes `solve(case,b)`. The keys `N`, `c`, `matrix` hold integer orders at least two, positive rational pairs and a symmetric array of rational pairs. Pair entries are numerator and denominator. With \(M=\sum N_i\) require \(32M\max |Q_{ij}/(c_ic_j)|\le1\). After grouping identical normalized rows, at most six orders beyond the largest are allowed, each at most four. Toys may have a small largest order.

The returned Arb list encloses the natural logs of \(D^N(z^h f)(0)\) for \(h=0\), then \(e_i\), then \(e_i+e_j\) with \(i\le j\) in row-major order. The solver leaves `ctx.prec` set to its working precision. It requires a positive ratio before taking each log and checks every final radius is below \(2^{-b-25}\). Failed checks cause precision retries, then an exception.

## Reduction and exact arithmetic

Substitute \(x_i=c_i z_i\). The new symmetric matrix is \(A_{ij}=Q_{ij}/(c_ic_j)\). Equal rows permit replacing each group of variables by its sum. Write \(R\) for the resulting matrix and \((n,\alpha)\) for the grouped counts of \(N-h\), with the largest original group first. By Leibniz and the chain rule the requested derivative equals
\[
  \prod_i (N_i)_{\underline{h_i}} c_i^{N_i-h_i}\ Z(n,\alpha).
\]
Here \(Z\) is the weighted sum of matchings on labelled vertices of those counts, with singletons weighted one and edges weighted \(R_{ij}\). This follows by expanding the exponential. Falling factorials are taken **before** grouping. In particular two distinct coordinates in one group yield \(N_iN_j\), while a repeated coordinate yields \(N_i(N_i-1)\).

All such matching sums are positive. Deleting one vertex gives a ratio of the full sum to the reduced sum equal to one plus a sum over possible partners. By induction each partner contributes its edge weight divided by a previous deletion ratio of at least \(1/2\). The new ratio is at least \(1-2(M-1)/(32M)>1/2\), starting at one.

For small types choose integral \(s_i\) so \(B_i=s_iR_{0i}\) and \(W_{ij}=s_i s_jR_{ij}\) are integers. The centered perfect-matching counts start at \(C_0=1\) and satisfy
\[
 |a| C_a=\sum_{i,j} a_i(a_j-\delta_{ij}) W_{ij} C_{a-e_i-e_j}.
\]
Invalid indices contribute zero. Each matching has \(|a|\) oriented distinguished edges. An axiswise binomial translation gives \(T_a=\sum_{u\le a}\binom au s^u C_{a-u}\), adding singletons. Choosing \(k_i\) vertices of each type to pair with the first group then gives
\[
 s^\alpha Z(n,\alpha)
 = \sum_{k\le\alpha,\ |k|\le n}
 \binom\alpha k B^k T_{\alpha-k}
 (n)_{\underline{|k|}} H_{n-|k|}(R_{00}),
 \qquad H_m(t)=\sum_j\frac{(m)_{\underline{2j}}}{2^j j!}t^j .
\]
The prefactors are computed as integers. The solver factors out \(H_n\) before interval evaluation.

## Scalar tail and cross-checks

For the symmetric tridiagonal matrix \(J_m\) with zero diagonal and off-diagonal entries \(\sqrt{1},\ldots,\sqrt{m-1}\), expansion of the determinant gives \(H_m(t)=\det(I-\sqrt{-t}J_m)\). Alternating signs conjugate \(J_m\) to its negative and each eigenvalue has modulus at most \(2\sqrt m\) by row sums. Pairing opposite eigenvalues gives factors \(1+t\lambda^2\), each with \(|t\lambda^2|\le1/8\). The absolute log tail past degree \(h\) is at most \(2m\,8^{-h-1}\).

For \(P=H_m\bmod t^{h+1}\), reverse the degree-\(h\) coefficient arrays of \(P\) and \(tP'\). Divide the second reversed polynomial times \(t^h\) by the first. Since the denominator is monic, the integer quotient gives the reversed coefficients of \(tP'/P\) through degree \(h\). Divide each positive-degree coefficient by its index and evaluate using Arb, enclosing the tail separately for each shifted order.

The Taylor control shares row normalization, grouping, the matching identities, the scalar log series and its spectral bound, and Arb. It instead uses a polynomial derivative recurrence in the small coordinates, a Riccati recurrence and propagation between orders. Reversed division follows the earlier scalar jump reference with the factor \(1/2\) included in \(H_m\). Agreement alone cannot verify shared assumptions. The toy test expands powers of the original exponent over rational coefficients and multiplies by \(\prod_i N_i!\), bypassing normalization and grouping. Its large scalar recurrence check tests consistency only.
