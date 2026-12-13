# Internal review of the bit bound

**Verdict.** The claim follows from [the fiber estimate](FiberReview.md) and effective real quantifier elimination. Fix the nonnegative integral matrix \(A\) with nonzero columns \(a_j\). Given binary \(\alpha\in\mathbb N^d\), positive rational \(c_j\) and \(b\ge1\), one can compute
\[
D^\alpha \exp\bigl(\textstyle\sum_j c_j x^{a_j}\bigr)(0)
\quad\text{and all its partial derivatives in }c_j
\]
with exact zeros and relative errors at most \(2^{-b}\) in deterministic time polynomial in \(b+L\), where \(L\) is the input bit length. The outputs have dyadic mantissas and signed binary exponents. Constants depend on \(A\). This gives no machine-precision guarantee.

## Tilt and feasibility

Write \(N=\|\alpha\|_1\), \(B=2+\|A\mathbf1\|_1\), \(\lambda_j=c_j t^{a_j}\). Seek \(t>0\) with \(\|A\lambda-\alpha\|_1<B\). If \(Ay=\alpha\) for nonnegative integral \(y\), minimize
\[
\sum_j \left(c_j e^{a_j\cdot u}-(y_j+1)a_j\cdot u\right)
\]
on the span of the columns. Each summand is bounded below and grows at both ends of its scalar argument. The map \(u\mapsto A^Tu\) is injective there, hence the sum is coercive. The gradient belongs to that span, so it vanishes at the minimum. Taking \(t_i=e^{u_i}\) gives \(A\lambda=\alpha+A\mathbf1\). Thus failure of the strict test implies an empty fiber. Every deletion fiber then also vanishes by \(z\mapsto z+e_j\).

For each prefix of the coordinates of \(t\), eliminate the remaining existential variables **once**, keeping \(c,\alpha\) and the prefix as parameters. These are fixed formulas over rational polynomials, with the one-norm expressed by finitely many sign inequalities. Evaluate the empty-prefix test first. After any extendible rational prefix the next admissible coordinate ranges over a nonempty open set by openness of coordinate projection.

Substitute the data and prefix, discard identically zero polynomials after evaluating their signs, and clear denominators. For prefix and data of total size \(H\), the resulting univariate polynomials have fixed degrees and \(O_A(H)\)-bit coefficients. The square-free part of their product, including the coordinate polynomial, has the same bounds by fixed-degree Euclidean division. Roots have modulus at most \(2^{O_A(H)}\) by Cauchy's bound, and distinct roots are separated by at least \(2^{-O_A(H)}\) by the nonzero integer discriminant after clearing denominators. Sturm bisection therefore isolates them and supplies dyadic samples in each complementary interval in polynomial time. Only a bounded number of root-containing intervals need refinement per depth. Evaluate the prefix formula at the samples. Openness ensures success, and the new prefix still has \(O_A(H)\) bits. There are only \(d\) steps.

## Grid and arithmetic

Use the fiber estimate for \(\beta=\alpha,\alpha-a_j\) with residual bound \(B+\max_j\|a_j\|_1\) and tolerance \(2^{-b-5}\). Negative targets are zero. Separate grids suffice. Each grid uses \(h=C_A(b+1)\) rounded up with a sufficiently large effective constant. Comparisons, stride floors, window endpoints and pivot feasibility use exact rational arithmetic and integer square roots. Indeed \(\lambda_j\le N+B\) by nonnegativity and nonzero columns. All indices have \(O_A(L+\log(b+1))\) bits. An empty retained grid certifies zero.

For either target the required quantity is \(\alpha!\sum_{Ay=\beta} c^y/y!\), **with the same \(\alpha!\)**. Replacing each retained probability by \(c^y/y!\) rescales the grid and full sum equally because \(t^{Ay}=t^\beta\). Include the stride product \(R\). Each retained weight is \(w=\alpha! R c^y/y!\). No derivative of the selected tilt or grid is involved.

Here is one explicit bit algorithm. Put \(p=b+\lceil\log_2(3N+2)\rceil+10\). Write each positive factor as \(2^k u\), \(1/2\le u\le1\). Use
\[
 -\log u=\sum_{r=1}^p (1-u)^r/r+\delta,\qquad 0\le\delta\le2^{-p}.
\]
For factorials group \(2^{k-1}\le s<2^k\) and sum the powers of \(2^k-s\) exactly over each block by telescoping \((i+1)^{r+1}-i^{r+1}\) recursively in \(r\). There are \(O(L+1)\) blocks per factorial. Power sums have \(O((p+1)(L+1))\) bits, and denominators can use \(p!\) times the \(p\)-th power of the block denominator. All rational arithmetic has polynomial bit cost.

Keeping \(K\log 2\) symbolic gives \(\log w=K\log 2+T+\eta\) with \(|T|\le3N+1\) and \(|\eta|\le(3N+1)2^{-p}\), since \(\sum y_j\le N\). Replace \(\log 2\) in \(S=K+T/\log 2\) by the same series at \(u=1/2\), bounded below by \(1/2\). Then \(|S-\log_2 w|\le6(3N+1)2^{-p}<2^{-b-7}\).

For \(J>0\) retained terms take \(E=\lfloor\max S\rfloor\). The normalized sum of \(2^{S-E}\) is at least one. Discard \(S<E-b-\lceil\log_2 J\rceil-8\), losing at most \(2^{-b-8}\) relatively. For survivors split off \(\lfloor S\rfloor-E\) and evaluate the remaining exponential by the degree \(b+12\) Taylor polynomial using the above approximation to \(\log2\). Its argument lies in \([0,1]\), so the Taylor tail is at most \(2/(b+13)!\). The surviving dyadic shifts are polynomially bounded. Exact rational summation of polynomially many such approximants, rounding to \(b+5\) significant bits and restoring \(E\) in the output exponent fit the claimed cost and error budget.

If spatial derivatives are also requested, run the value algorithm afresh at \(\alpha+e_i\). An empty original fiber alone says nothing about these increased targets.
