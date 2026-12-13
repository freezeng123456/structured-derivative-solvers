# A relative algorithm for sums of factorial ratios over a fixed number of counts

Private proposed theorem. The aim is to handle the variable numbers of occurrences in a positive differentiation problem. All inputs below are binary unless specified. Dimensions and the number of factorial arguments are fixed. The numbers in the linear constraints, including monomial exponents, may vary.

## Theorem

Let \(P\subset[0,U]^n\) be any rational polytope given by linear inequalities and equalities, \(U\ge1\) an integer. Let \(z_i(x)\), \(1\le i\le q\), be integer affine forms nonnegative on \(P\). Partition some indices into disjoint rows \(J\); leave others unassigned. Write \(m_J=\sum_{i\in J}z_i\). Let \(l_\nu(x)\) be a fixed number of integer affine forms at least one on the retained points, and \(e_\nu\) fixed signed integers. Consider
\[
 Z=\sum_{x\in P\cap\mathbb Z^n}
 \left(\prod_i w_i^{z_i(x)}\right)
 \frac{\prod_J m_J(x)!}{\prod_i z_i(x)!}
 \prod_\nu l_\nu(x)^{e_\nu},\qquad w_i\in\mathbb Q_{>0}.               \tag{1}
\]
There is a deterministic algorithm, polynomial in the input length and \(b\ge1\), returning zero exactly or a binary mantissa and binary integer exponent with relative error at most \(2^{-b}\). Fixed-dimensional polynomially many nonnegative sums of this type and explicitly given nonnegative rational prefactors are allowed. A monomial factor with positive exponent that can vanish is handled by restricting to \(l_\nu\ge1\). Constants \(z_i\) with \(w_i=1\) allow row offsets. A pure numerator offset \((\beta+\sum z_i)!\) is obtained by adding that constant cell and restoring the scalar \(\beta!\).

The algorithm is a bit bound. Exact summation of the original weights could require exponentially many output bits. The proof uses weighted lattice summation and lattice basis reduction. It requires no uniform interior maximum and no lower bound on \(Z>0\).

## 1. Dyadic cells and entropy

Let \(L\) be the input length. Partition each \(z_i,l_\nu\) into zero if allowed, or a dyadic interval \([D,2D-1]\) with positive integral \(D\) a power of two. There are polynomially many choices since the number of forms is fixed and their maxima have \(O(L)\) bits. In a cell \(K\) remove the zero factorial arguments and empty rows. Each surviving \(z_i\), and likewise each \(m_J\), varies by a factor of at most two on its real polytope. This decomposition need only cover the lattice points.

Writing \(g(u)=u\log u-u\), define the real function
\[
 \Phi(x)=\sum_i z_i(x)\log w_i+\sum_J g(m_J(x))-\sum_i g(z_i(x)).
\]
It is concave. For each row this follows from \((\sum h_i)^2/\sum z_i\le\sum h_i^2/z_i\). A fixed positive cell contributes zero directional increment if it is constant, but its value still appears in the row sum. On the lattice, let \(W(x)\) denote the summand in (1). There is an explicit \(E=O(L+1)\) with \(|\log W(x)-\Phi(x)|\le E\). For each factorial use \(0\le\log k!-g(k)\le 1+\log k\) by integral comparison for \(k\ge1\); add \(\sum_\nu |e_\nu|\log\max l_\nu\). One can round up these bounds using binary lengths.

## 2. Computing a rational center

On any current nonempty real polytope \(K\) in the cell find a rational \(a\in K\) and rational vector \(v\) such that for all \(x\in K\)
\[
 v\cdot(x-a)\le1,\qquad |(v-\nabla\Phi(a))\cdot(x-a)|\le1/4.       \tag{2}
\]
Here is a direct bit algorithm. First approximate the maximum value from below, returning a point within \(2^{-C(L+1)}\) in **absolute** value for a sufficiently large explicit \(C\). The operator norm of the negative Hessian on the cell is bounded by \(D=\sum_i\|\nabla z_i\|^2\) since every retained argument is at least one. With \(J=1+nU^2 D\), an ascent slope \(\nabla\Phi(a)\cdot(x-a)>1/2\) would gain at least \(1/(8J)\) on moving by \((x-a)/(2J)\). Demand error less than \(1/(8J)\). Approximate each gradient component at the returned point to \(1/(4nU)\) to obtain (2).

For completeness, one can maximize to this absolute precision by nested one-dimensional searches. Coordinates are in fixed number. Project onto the first remaining coordinate by linear programming and use the maximum over each section as the concave univariate function. Recurse on sections for value queries, retaining rational witnesses. Empty sets and singleton projections are handled by linear feasibility and substitution. On an interval compare the two trisection points to absolute tolerance \(\delta\) and remove the outer third with the lower estimate. Concavity bounds any loss of the current maximum by \(2\delta\). After \(k\) steps also query both endpoints of the remaining interval. If the original maximum in this search was lost, the current maximum is at an endpoint. If one original maximizer remains, choose the endpoint toward the more distant end of the original interval. Concavity bounds its loss by \(2(2/3)^k\) times the original function range. A range bound \(2^{O(L+1)}\) follows directly from the formula. Thus \(O(L+\log(1/\text{tolerance}))\) steps suffice with each child tolerance a sufficiently small fraction of the parent tolerance divided by the step count. There are polynomially many queries at fixed depth. Rational endpoint sizes grow polynomially by vertex enumeration and trisection in fixed dimension. Logarithms of positive rationals at the leaves are computable by range reduction and a geometric series with polynomial precision. Budget the child error for both the value estimate and its witness by choosing the best estimated witness within that budget. This proves the center claim also on lower-dimensional intersections.

## 3. Linear inequalities detecting the significant part

Define the affine reference levels
\[
 u_i(x)=z_i(a)m_J(x)/m_J(a)\ (i\in J),\qquad
 u_i(x)=z_i(a)\ \text{otherwise}.
\]
The entropy identity is
\[
 \Phi(a)-\Phi(x)=\nabla\Phi(a)\cdot(a-x)+
       \sum_i D(z_i(x),u_i(x)),\qquad D(y,u)=y\log(y/u)-y+u.       \tag{3}
\]
For a row the divergence for its total subtracts out of the sum of the single-cell divergences. This is exactly the reason to include an offset \(\beta\) as another cell, even though its own value is constant. Both arguments in each \(D\) are between \(z_i(a)/2\) and \(2z_i(a)\). Taylor's theorem in the first argument gives
\[
 \frac{(z_i-u_i)^2}{4z_i(a)}\le D(z_i,u_i)\le
             \frac{(z_i-u_i)^2}{z_i(a)}.
\]

Choose dyadic \(\rho_i\) with \(z_i(a)\le\rho_i^2\le4z_i(a)\). For \(t\ge1\) a power of four let \(K_t\subset K\) be defined by
\[
 v\cdot(a-x)\le t,\qquad |z_i(x)-u_i(x)|\le\rho_i\sqrt t .
\]
These are rational inequalities. With \(M=2+4q\), (2)–(3) give
\[
 x\in K_t\Rightarrow\Phi(a)-\Phi(x)\le Mt,\qquad
 x\notin K_t,\ x\in K\Rightarrow\Phi(a)-\Phi(x)\ge t/4-5/4 .
\]
For the second implication either the slope inequality fails or one divergence is large and the true slope loss is bounded below by \(-5/4\).

## 4. Finding a scale and slicing the lattice

Test lattice feasibility of \(K\). Empty cells contribute zero. Let \(C\) be a power of four at least \(4(M+2)\). Let \(H\) be the least power of four above
\[
     2E+n\lceil\log_2(U+1)\rceil+b+10+\lceil\log_2(n+1)\rceil .
\]
Find the first \(t=H,4H,16H,\ldots\) for which \(K_t\) contains a lattice point. The search has polynomial length because the rational forms on \(K\) have at most polynomially many bits and eventually all bounds are vacuous. Discard \(K\setminus K_{Ct}\). Its total weight is at most
\[
 (U+1)^n\exp\{2E+5/4-(C/4-M)t\}
\]
times the weight of a point in \(K_t\), by Section 3. This is below \(2^{-b-6}/(n+1)\). When \(t=H\) go directly to Section 5.

When \(t>H\), \(K_{t/4}\) is lattice-free. Its affine hull is that of \(K\) since all added inequalities are strict at \(a\). Parametrize the lattice in that hull by \(\mathbb Z^k\). There is a computable nonzero integer linear form of bounded width on \(K_{t/4}\), by the argument below. The homothety about \(a\) with factor \(1/(4C)\) sends \(K_{Ct}\) into \(K_{t/4}\) by linearity and convexity. Hence the same width is bounded by a fixed constant on \(K_{Ct}\). Slice the latter along the integer levels of the form and **restart Section 2** on each intersection. There are boundedly many disjoint children and each has lower affine dimension. In dimension zero the point can be tested directly. This prevents any dependence of the polynomial approximation degree on a potentially exponential gap between a continuous and a discrete maximum. At each depth the discarded weights are from disjoint parent cells, so total loss is bounded by \(2^{-b-6}\) times the original sum.

**Width subroutine.** Eliminate the rational affine hull equations over the integers by extended gcd and unimodular changes of coordinates, at most \(n\) independent equations. Detect an inconsistent lattice at once. On a full-dimensional bounded polytope in lattice coordinates, choose a maximum-volume simplex of vertices \(v_0+T\Delta_k\), where \(\Delta_k=\operatorname{conv}(0,e_1,\ldots,e_k)\). Vertex enumeration and determinant comparisons are polynomial at fixed dimension. In coordinates \(T^{-1}(x-v_0)\) the polytope lies in \([-1,1]^k\) by the determinant replacements, and contains the ball of radius \(1/(2k)\) centered at \(\mathbf1/(2k)\).

Use [LLL reduction](https://doi.org/10.1007/BF01457454) with parameter \(3/4\) on the lattice \(T^{-1}\mathbb Z^k\), clearing a common denominator first. Round the center to its affine translate by nearest-plane rounding in reverse basis order. The rounding error has norm at most \(\sqrt k\,\max_i\|b_i^*\|/2\) in terms of Gram–Schmidt lengths. If no lattice point in the ball is found, some length exceeds \(1/(k\sqrt k)\). The reduction inequalities give \(\|b_k^*\|\ge 2^{-(k-1)/2}/(k\sqrt k)\). Thus \(b_k^*/\|b_k^*\|^2\) is a bounded vector of the dual lattice \(T^T\mathbb Z^k\) since it pairs to zero with the first \(k-1\) basis vectors and to one with the last. It gives the required integer linear form of width at most \(2\sqrt k/\|b_k^*\|\). The same subroutine gives the needed feasibility algorithm by recursively testing its boundedly many slices whenever rounding fails. This is the usual fixed-dimensional lattice-width approach. Dimension drops bound both recursion depths. Rational data sizes grow polynomially because vertices, reduced bases and substitutions have polynomial binary lengths and the number of nested dimension drops is fixed.

## 5. Summation on a retained leaf

All remaining lattice points obey \(|\log W(x)-\Phi(a)|\le M C H+E+2\). Choose a rational \(c\) within \(1/4\) of \(\Phi(a)\) and put \(R=M C H+E+4\). Approximate \(\log W(x)-c\) by a rational polynomial \(Q(x)\) to absolute error \(2^{-b-10}\) on the lattice points only.

Here is a construction without a special-function oracle. Each factorial argument \(z\) varies on a positive integer interval \([D,2D]\), using the sum of the dyadic lower bounds for row totals. For \(D<j\le2D\), approximate
\[
 \log j=\log(2D)-\sum_{r=1}^p \frac{(1-j/(2D))^r}{r}
              +O(2^{-p}).
\]
Sum this polynomial for \(j=D+1,\ldots,z\) by the telescoping formula for sums of powers. Add a rational approximation to \(\log(D!)\) obtained by the same calculation over dyadic blocks. Individual logarithms of \(l_\nu\) are still simpler. Approximate \(\log w_i\) with guard bits for multiplication by the integer affine counts. Taking \(p=O(L+b+1)\) with sufficiently many guard bits gives the required error. All polynomial coefficients have polynomial bit lengths, for instance by clearing powers of \(2D\) and \(p!\) in each block.

Taylor approximation of \(\exp Q\) on \([-R-1,R+1]\) through \(O(R+b+1)\) terms gives relative error below \(2^{-b-7}\) using the factorial remainder bound and the lower bound \(e^{-R-1}\). The resulting polynomial has polynomial degree, size and coefficient bits since \(n\) is fixed. Sum it **exactly** on the lattice points of the retained rational polytope by [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1 and proof of Lemma 3.3](https://arxiv.org/pdf/math/0410111#page=3), clearing rational denominators. Their degree dependence is polynomial in the degree itself, which is essential here. This is one use of polynomial lattice summation, not an invocation of an optimization scheme with accuracy cost exponential in \(b\).

Restore \(e^c\) in binary floating representation with polynomial guard bits and add positive contributions from disjoint leaves. Standard range reduction or the explicit argument in [the bit review](BitReview.md) suffices, since \(|c|\) can be exponential while its binary length is polynomial. There are polynomially many leaves. Smaller terms can be dropped beyond \(b+O(1)+\lceil\log_2(\#\text{leaves})\rceil\) binary places below the largest exponent. Keeping the numerical error below \(2^{-b-3}\) and adding the trimming and approximation errors proves the claim.

## Consequences

* With \(z_i=x_i\) and no rows this covers the [exponential-polynomial problem](Theorem.md) even for **binary variable exponent matrices**, with a fixed number of monomials. For \(Ax=\alpha\) a valid cap is \(\|\alpha\|_1\). The earlier fixed-matrix algorithm has a more explicit sample count and a different mechanism.
* Fixed products of powers of positive sparse polynomials use one row per factor, with row totals prescribed by the powers. The exponents and powers can all be binary inputs. Arbitrary monomial-coefficient partial derivatives lower the corresponding multiplicities by fixed input amounts, multiplying by falling factorials and shifting target exponents. A vanished falling factorial is an exact zero.
* For slot counts in [positive implicit systems](NullAudit.md) the affine row totals can vary. Expand the nonnegative directed-forest multiplier on each active set, then apply (1) term by term. The condition \(m_J\ge1\) permits a factor \(1/m_J\) producing \((m_J-1)!\). Fixed row demands are unnecessary.

[Prior work](WeightPrior.md) · [Generalization via convex approximation](WeightConvex.md) · [A two-dimensional hardness boundary with reciprocal binomials](HardCrit.md).
