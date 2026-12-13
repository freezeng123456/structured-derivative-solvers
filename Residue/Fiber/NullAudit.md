# Fixed nullity for positive implicit systems

**Independent internal review.** The extension of [the factorial-ratio argument](Weighted.md) works. Two details matter. The support test uses counts *before* differentiation. Width recursion can now have polynomially many children at each of a bounded number of levels. This is a bit-complexity result. It gives no useful bound on the cost or stability of an implementation in machine precision.

## Claim

Take an explicitly listed system
\[
 Y_v=\sum_{j\in J_v} w_j x^{a_j}Y^{b_j},\qquad
 w_j\in\mathbb Q_{>0},\qquad |a_j|\ge1\text{ or }|b_j|\ge2 .
\]
All indices and exponents are nonnegative integers. The \(w_j\) are independent slot variables evaluated at the given rationals. Let \(A\) have columns \((a_j,e_{v(j)}-b_j)\) with \(j\in J_{v(j)}\). Fix only an upper bound \(d\) on the column nullity over \(\mathbb Q\). The numbers of inputs, slots and types may grow.

Given binary \(\alpha,\beta,\gamma\) and precision \(p\ge1\), one can evaluate
\[
 S=[x^\alpha]\partial_w^\beta Y^\gamma
\]
and all \(\partial_{w_j}S\) with exact zeros or relative error at most \(2^{-p}\) in deterministic time polynomial in the binary input length and \(p\), for fixed \(d\). Outputs have binary mantissas and signed binary exponents. Raw input derivatives multiply these answers by \(\alpha!=\prod_i\alpha_i!\). The degrees of the complexity polynomials may depend on \(d\).

## 1. Normalization and support

Use the zero-constant solution. If \(\gamma=0\), \(S\) is one exactly when \(\alpha=\beta=0\), and all weight gradients vanish. Otherwise, count vectors \(k\) must satisfy
\[
 Ak=(\alpha,\gamma),\qquad \ell=k-\beta\ge0,\qquad
 \sum_j k_j \le N=2|\alpha|-|\gamma|.
\]
Indeed \(\sum_j(2|a_j|+|b_j|-1)k_j=N\) and each multiplier is at least one. Reject \(N<1\) or \(|\beta|>N\). The bound makes the marked expansion finite at the requested order.

Set
\[
 m_v=\sum_{j\in J_v}k_j,\quad B_v=\sum_{j\in J_v}\beta_j,\quad
 K_{vu}=\sum_{j\in J_v}k_j b_{ju},\quad I=\{v:m_v>0\}.
\]
All determinants and row products below use **only** \(I\). The balance for any absent type forces its root and all demands into it to vanish. Write \(r=|I|\) and \(D=\det(\operatorname{diag}(m_I)-K_{II})\). The contribution of \(k\) is
\[
 \left(\prod_v B_v!\right)D\,F,\qquad
 F=\left(\prod_{v\in I}
   \frac{m_v!}{m_v B_v!\prod_{j\in J_v}\ell_j!}\right)
   \prod_j w_j^{\ell_j}.
\]
Equivalently the contribution is
\(D\prod_{v\in I}(m_v-1)!\prod_j (w_j^{\ell_j}/\ell_j!)\).

To check [the forest formula](NullAudit.md), mark each type by \(t_v\) and extract \(t^m\), setting unused markers to zero first. Apply [Bernardi and Morales, Theorem 16](https://arxiv.org/pdf/1206.0598#page=14) with active multiplicities \(m_v\), equation polynomials \(g_v(y)=\sum_{j\in J_v}w_jx^{a_j}y^{b_j}\) restricted to active variables, and output \(g_0(y)=y^\gamma\). If a nonzero constant term is required, add independent formal constants and specialize them to zero after extraction. Each coefficient identity is polynomial in those constants by recursion in marker degree. In \(\prod_v g_v^{m_v}\), a fixed \(w^k\) chooses the multinomial factor \(\prod_v m_v!/\prod_j k_j!\). In the tree version of inversion, each nonroot label \(u\) differentiates exactly one parent's factor in \(y_u\). After the compensating \(y_u\), this gives \(K_{vu}\) for parent \(v\), or \(\gamma_u\) for parent 0. The \(y^m\) condition is the type balance. Inversion also divides by \(\prod_{v\in I}m_v\). Finally \(\partial_w^\beta\) changes \(w^k/\prod k_j!\) to \(w^\ell/\prod\ell_j!\). There is no \(\beta!\) normalization.

For a direct determinant check, column \(u\) is
\(\gamma_u e_u+\sum_{v\ne u}K_{vu}(e_u-e_v)\).
Expand by columns. Choosing a directed cycle gives dependent columns. Every acyclic choice has determinant one for the unweighted columns in parent-first order. Thus \(D\) sums the incoming-edge products of trees rooted at 0 with edges \(0\to u\) of weight \(\gamma_u\) and \(v\to u\) of weight \(K_{vu}\). A positive term exists exactly when every active type is reachable from 0, by choosing a predecessor on a shortest path. In this case on integral points
\[
 1\le D\le\prod_{u\in I}\left(\gamma_u+\sum_{v\ne u}K_{vu}\right)
 \le\prod_{u\in I}m_u\le N^r .
\]
The middle estimate counts all choices, including cyclic ones. The sign test depends only on which \(k_j\) are positive. For example, with \(Y=wx,\ \alpha=\beta=\gamma=1\), the only surviving term has \(\ell=0,\ k=1\) and derivative one. Dropping the differentiated slot from the graph gives a wrong answer.

## 2. Full integer lattice in bounded coordinates

Let \(h=\dim\ker A\le d\). Check rational consistency, choose a nonsingular rank-size minor, and leave its complementary columns as free counts \(t\in\mathbb Z^h\). Cramer's rule expresses the dependent counts as \((c+Ht)/\Delta\), with \(\Delta>0\) the absolute minor determinant. All entries have polynomial bit lengths by determinant bounds. The remaining conditions for integrality are linear congruences modulo \(\Delta\). Merely clearing denominators on a rational kernel basis can miss lattice points.

Start with \(t=t_0+Tz=z\), \(z\in\mathbb Z^h\). After substitution into each successive congruence, reduce its row \(a\) and right side \(b\) modulo \(\Delta\). A zero row is immediate. Otherwise use extended gcd to choose unimodular \(V\) with \(aV=(g,0,\ldots,0)\). Solve \(gy_1=b\bmod\Delta\). Reject if impossible. Otherwise write \(y_1=u+\delta z'_1\) with \(0\le u<\delta=\Delta/\gcd(g,\Delta)\) and use \(z=V(u e_1+\operatorname{diag}(\delta,1,\ldots,1)z')\). This updates \(t_0,T\) bijectively on the allowable integer points. With \(h\) fixed, reducing the row first gives transformations of \(O_d(\log(2\Delta))\) bits. The bit lengths of \(t_0,T\) therefore grow by an additive polynomial per step. For \(h=0\), check divisibility directly.

At completion, all count forms are integral affine in \(z\), since they are integral at \(0\) and each unit vector. Pull back the inequalities \(k\ge\beta,\ \sum k_j\le N\). From \(0\le t_i\le N\) and \(z=T^{-1}(t-t_0)\) obtain a box of polynomial binary length, then translate by an integer vector to \([0,U]^h\), \(U\ge2\). Keep \(U\) distinct from the original count cap \(N\). A zero-dimensional case can be evaluated directly with the logarithmic arithmetic below.

## 3. Polynomially many support and scale choices

For each slot and \(s=1,2,4,\ldots\le N\), split each current polytope into the two closed sets
\[
 \ell_j\le s-1,\qquad \ell_j\ge s .
\]
Discard pieces infeasible over the reals at each split. This preserves exactly the integer points with no overlap. Every surviving prefix determines a distinct strict sign pattern of the hyperplanes \(\ell_j=s-1/2\) processed so far, even when the retained polytope is lower dimensional. A constant test with equality everywhere leaves no child. With \(H\) cuts the number of such strict patterns is at most \(\sum_{i=0}^h\binom H i\), by the usual induction counting regions split on the newest hyperplane. Here \(H=O(\#\text{slots}\cdot\log(2N))\). All linear feasibility checks have polynomial cost.

Each \(\ell_j\) is zero or on a positive dyadic interval. Hence \(k_j=\ell_j+\beta_j\) has fixed support, so \(I\) and the graph are fixed on a piece. Reject failures of reachability and of lattice feasibility. A remaining point is positive for \(S\). For the \(j\)-th weight gradient the additional factor is \(\ell_j/w_j\), with the whole piece zero or the numerator between 1 and \(N\). This permits one common trimming scheme and exact zero detection for every requested output.

## 4. Trimming with a growing number of rows

For [Weighted.md, §§1–4](Weighted.md) use the positive \(\ell_j\) and one constant cell \(B_v\) when positive in each active row. Keep the constant in the entropy and the divergence slabs. The row sums are \(m_v\), with positive lower endpoints obtained by summing the cell lower endpoints. The factor \(1/m_v\) can use this same interval. Denote the number of retained cells by \(q\). Form \(\Phi\) there with constant-cell weight one. For \(W=F,DF\) or \(DF\ell_j\) when positive, a common lattice bound is
\[
 |\log W-\Phi|\le E=(q+r)(1+L_N)+(r+1)L_N,\qquad
 L_N=\lceil\log_2(N+1)\rceil .
\]
There are \(q+r\) factorial errors, the log correction from \(D/\prod m_v\) or \(1/\prod m_v\) lies in \([-r\log N,0]\), and the extra numerator costs at most \(\log N\). The factors \(\prod B_v!\) and \(1/w_j\) remain outside. In particular no real lower bound for the determinant near a continuous optimizer is needed.

The concavity, divergence and center estimates in that argument are sums over the cells. All coefficient lengths are polynomial from §2. A range bound for \(\Phi\), Hessian bound and box diameter have polynomial **binary lengths**. Use these computed lengths in the center precision and the nested searches, whose depth is at most \(d\). Use \(M=2+4q\), choose \(C\) the *least* power of four at least \(4(M+2)\), and use the initial scale of §4 there with \(n=h,\ b=p+10\) and the enlarged \(E\). Now \(C=O(q+1)\). The lattice-free body has width \(O_d(1)\) in the computed direction. Its retained enlargement has width \(O_d(C)\). Thus each restart has polynomially many children at depth at most \(h\). On each parent, the tail bound compares to one lattice witness for each surviving output using the same \(E\). The disjointness at each depth controls relative losses with no dependence on the smallest gradient. In particular a node with positive mass always retains a positive witness.

## 5. Exact determinant and polynomial summation

Fix the active minor from the piece throughout interpolation, including evaluations outside the piece. Its entries are affine integer forms in \(h\) coordinates. Degree at most \(r\) suffices for \(D\). If their coefficients are bounded by \(2^\tau\), the coefficient one-norm is at most \(r!((h+1)2^\tau)^r\) by expansion. Compute the polynomial by the tensor grid \(\{0,\ldots,r\}^h\) using exact integer determinants and rational Lagrange interpolation. The grid has polynomial size. Evaluation bit lengths are polynomial by the same determinant bound. Each univariate denominator divides \(r!\) and each numerator has coefficient one-norm at most \((r+1)!\). Thus \((r!)^h\) suffices as common denominator during interpolation with polynomial intermediate bit lengths. No forest expansion is performed.

On a terminal leaf approximate \(\exp(-c)F\) by the rational polynomial in [Weighted.md, §5](Weighted.md). The same \(E\) bounds its logarithmic range after centering. The Taylor degree bound grows polynomially because \(M,C,E\) and the initial scale have polynomial **values**. For the log approximation allow guard bits for the number of cells and all binary argument sizes. Each factorial block uses a polynomial degree and polynomial coefficient bits by finite sums of powers. Substituting affine forms and multiplying polynomially many bounded-degree factors in fixed dimension preserves polynomial size here. Explicitly, clear one common denominator for the log polynomial \(Q\). For a Taylor truncation at degree \(a\), its denominator raised to \(a\) times \(a!\) suffices. Powers of the numerator have coefficient one-norm at most the corresponding powers of its one-norm.

Multiply the resulting polynomial exactly by \(D\), and by \(\ell_j\) for each requested nonzero gradient numerator. Relative error survives pointwise by positivity on the lattice. Sum each polynomial exactly by [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1 and proof of Lemma 3.3(i)](https://arxiv.org/pdf/math/0410111#page=3), using polynomial dependence on actual degree at fixed dimension. Signed monomial coefficients cause no rounding loss. There are polynomially many such sums. Restore \(e^c\), combine positive leaf values, restore \(\prod B_v!\), the gradient divisors and any requested \(\alpha!\) with polynomial guard precision as in [BitReview.md](BitReview.md). In particular the factorial scalars are handled by logarithms, never expanded as binary integers. Rounding the combined log of the scalar factors to absolute error \(2^{-p-6}\) and the positive scaled sums to relative error \(2^{-p-6}\) leaves ample margin with the trimming and Taylor budgets above.

The argument presumes the stated occurrence cap or an independently proved bound of polynomial binary length. For example \(Y=wx+cY\) violates the slot condition. It can have unbounded unary chains at fixed input order, so this proof does not cover it.

## A check that separates three failure modes

Take \(Y=w_1x+w_2xZ,\ Z=w_3x+w_4xZ\) and extract \([x^n]Y\). The balance matrix has nullity one. Its fiber satisfies \(k_1=1-k_2,\ k_3=k_2,\ k_4=n-1-k_2\).

* At \(n=1\), \(Z\) is absent and the reduced determinant is one. The full determinant would incorrectly give zero.
* At \(n\ge2\) both types are active for both choices of \(k_2\), but \(D=k_2\). The solution with \(k_2=0\) contains an unreachable loop. Differentiating \(n-1\) times in \(w_4\) leaves precisely this solution, so the derivative is zero despite lattice feasibility.
* At \(n\ge2\), differentiating once in \(w_2\) and \(s\le n-2\) times in \(w_4\) leaves \(k_2=1\) with \(\ell_2=0\). The edge into \(Z\) persists. The formula gives \(w_3 w_4^{n-2-s}(n-2)!/(n-2-s)!\). Its further \(w_2\) derivative vanishes, as does the \(w_4\) derivative when \(s=n-2\).

All three follow independently by expanding \(Y=w_1x+w_2w_3x^2/(1-w_4x)\).
