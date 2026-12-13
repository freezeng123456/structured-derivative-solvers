# Graph size can vary when the number of free counts stays bounded

Private extension of the [factorial-sum theorem](Weighted.md). This is a proposed deterministic bit-complexity algorithm for arbitrary mixed orders. It relies on nonnegative coefficients and gives no small runtime constant.

## Derivative theorem

Take explicit equations
\[
 Y_v=\sum_{j\in J_v}w_j x^{a_j}Y^{b_j},\qquad
      |a_j|\ge1\ \text{or}\ |b_j|\ge2.
\]
All graph dimensions, nonnegative rational slot weights, nonnegative integer monomial exponents and requested orders \(\alpha,\beta,\gamma\) may be input data. Assume independent slot parameters. Let \(C\) be the integer matrix with column \((a_j,e_v-b_j)\) for slot \(j\) of equation \(v\). Fix only an upper bound \(k\) on the nullity of \(C\) over the rationals.

**Claim.** There is a deterministic algorithm polynomial in the input length and \(p\) returning the mixed derivative
\[
        \left.\partial_x^\alpha\partial_w^\beta Y^\gamma\right|_{x=0}
\]
as exact zero or to relative error \(2^{-p}\) with binary exponent. Evaluating every first slot gradient of this result costs a polynomial number of calls. The result uses a polynomial whose degree depends on \(k\). A zero evaluation at one parameter point does not by itself imply zero derivatives there.

## Reduction to a low-dimensional lattice

Use [the count identity](Application.md) or [the earlier derivation](NullAudit.md). Full counts \(c=\beta+x'\), \(x'\ge0\), obey \(Cc=(\alpha,\gamma)\). For \(w_j=0\) impose \(x'_j=0\). The identity
\[
      \sum_j (2|a_j|+|b_j|-1)c_j=2|\alpha|-|\gamma|
\]
bounds every full count by \(U=2|\alpha|\). If \(\gamma=0\) handle the constant output directly. Inconsistency implies zero.

Use [polynomial-time integer normal forms with transformations](https://epubs.siam.org/doi/10.1137/0208040) to parametrize *all* integral solutions of the equalities as \(x'=x'_0+T z\) with \(z\in\mathbb Z^h\), \(h\le k\), and \(T\) full column rank with polynomial bit sizes. Invert an independent \(h\)-row minor to obtain a box for \(z\) of polynomial bit length from \(0\le x'_j\le U\). Translate it to the positive orthant. The equations can have negative coefficients. Only the counts on the resulting polytope must be nonnegative.

Let \(m_v=\sum_{j\in J_v}c_j\), \(K_{vu}=\sum_{j\in J_v}c_j b_{ju}\). On active types \(m_v>0\) the summand for the derivative, before the constant factor \(\alpha!\), is
\[
 D(z)\prod_{v\ {\rm active}}\frac{m_v!}{m_v}
       \prod_{j:w_j>0}\frac{w_j^{x'_j}}{x'_j!},
 \qquad D(z)=\det(\operatorname{diag}(m)-K).
\]
Slots with zero weight and residual count zero can equivalently use the base one. For the row offset \(\sum_{j\in J_v}\beta_j\) add one constant factorial cell and restore the corresponding factorial outside the sum.

## Only polynomially many cells

The number of affine arguments may now vary. Divide each \(x'_j\) into zero or dyadic integer intervals. This automatically fixes the full count support, the active types and dyadic comparability of positive \(m_v\), by adding the nonnegative offsets. Split at successive **half-integer** boundaries between consecutive integer ranges. For a cut at \(c+1/2\) on a given affine form keep the two closed constraints \(\le c\) and \(\ge c+1\), testing real feasibility before retaining children. This keeps every lattice point exactly once. Even on lower-dimensional sets each surviving branch realizes a distinct strict sign pattern of the cuts performed. There are at most \(\sum_{j=0}^h\binom{H}{j}\) such patterns for \(H\) hyperplanes in \(\mathbb R^h\), by the hyperplane arrangement recurrence. Here \(H\) is polynomial in the input size. Thus constructing all nonempty cells takes polynomial work.

## The determinant costs polynomially many coefficients

On a cell all nonzero arrows \(u\to v\) with weight \(K_{vu}\) and roots of positive weight \(\gamma_u\) are fixed as a support pattern. The balance equations rewrite column \(u\) as
\[
 \gamma_u e_u+\sum_{v\ne u}K_{vu}(e_u-e_v).
\]
Expanding gives nonnegative rooted forests. There is such a forest precisely when every active vertex has a path following the arrows to a possible root. Test by graph search. If false drop the cell. Otherwise every retained integer point has
\[
                       1\le D(z)\le\prod_{v\ {\rm active}}m_v.
\]
Integrality proves the first inequality. For the second, allow cycles and multiply the sums of all possible choices at each vertex. Each sum is \(m_v-K_{vv}\). This bound controls the effect of the determinant in the **tail estimates**, without enumerating all forests.

The determinant itself is a polynomial in \(h\) variables of degree at most the number of active types. Recover it by tensor-product interpolation on an integer grid through that degree. Evaluate determinants by exact rational or integer elimination. The grid has polynomial size at fixed \(h\), and the entry lengths, determinant lengths and interpolation coefficients have polynomial bit bounds by the determinant formula and integer-grid interpolation. The polynomial may have negative coefficients. Its values at the relevant lattice points are strictly positive.

## Changes to the weighted algorithm

Use the proof of [Weighted](Weighted.md) on each retained cell.

* The entropy includes all row offsets as constant cells. Its absolute correction bound now adds \(\sum_v\log\max(1,U)\) for the determinant and the reciprocal factors together. All logarithmic ranges and counts of arguments are polynomially bounded in bits.
* The number \(q\) of factorial arguments can be polynomial. Take \(M=2+4q\) and the first power of four \(C\ge4(M+2)\). Thus the width estimate yields polynomially many slices per node. The depth is at most \(h\). The nested one-dimensional searches, lattice subroutines and exact polynomial lattice sums still use fixed dimension. Rational data sizes stay polynomial under this bounded number of nested substitutions.
* On the final retained cells, approximate the log weight **excluding** the determinant. Keep the factors \(1/m_v\) in the approximation using their dyadic ranges. The shift by the entropy at the center still leaves a polynomial range, since the correction estimate can omit the determinant too. Multiply the resulting rational polynomial by the exact interpolated determinant before weighted lattice summation. At each contributing point this preserves relative accuracy. Accumulation is exact up to the stated scalar approximations even though polynomial coefficients can cancel.

Multiplication by the input and offset factorials, with guard bits for their number, gives the asserted output. A positive formula is detected on exactly the retained cells containing an integer point. This proves the claim.

## Other access models

The same proof applies to the fixed-nullity balance matrix of a product of positive polynomial powers, with additional equations for the row totals. It applies to an exponential of a nonnegative polynomial after removing its constant term, even when the number of monomials varies, by using the exponent matrix itself and no factorial rows. Zero coefficient slots with requested partials must first be shifted by those orders.

For an acyclic graph of explicit positive polynomial gates, use a separate equation per gate and a terminal equation \(X_i=x_{0,i}+h_i\) for each input translated to a nonnegative base point. Keep powers in binary. The variable \(h_i\) is marked. All constant slots and linear dependencies are now allowed by acyclicity. With depth \(D\) and maximum number \(B\) of children per occurrence counted with multiplicity, a bound on total occurrences is \(|\gamma|(1+B)^{D+1}\). It has polynomial bit length. The count identity still applies with this bound, giving the same conclusion when the **augmented** matrix has bounded nullity. Unknown shared parameter derivatives require their own markers and a new nullity check.

The separate [silent-expansion argument](Application.md) for fixed systems has different hypotheses and can use algebraic weights. This graph-size extension uses rational weights and the explicit count bound.

[Independent internal review](NullAudit.md) gives the simultaneous gradient argument at positive weights and a counterexample to checking only active types.
