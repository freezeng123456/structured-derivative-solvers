# Summing exponentials of polynomials close to convex functions

Private argument, 13 December 2026. This is an internal generalization of the multinomial calculation. An [independent internal review](ConvexCrit.md) identified qualifications to the input model and optional extension, incorporated here.

## Statement

Fix the dimension \(d\). Let \(P\) be a bounded rational polytope given by explicit binary rational inequalities and \(p\) a rational polynomial given by an explicit list of binary rational monomial coefficients, of degree \(D\) (charged in unary). Suppose a continuous convex function \(F\) exists on \(P\) with \(|F-p|\le E\), for a supplied nonnegative integer \(E\) charged in unary. Then
\[
      Z=\sum_{x\in P\cap\mathbb Z^d}\exp(-p(x))
\]
admits deterministic relative error \(2^{-b}\) in polynomial bit time in the encoding length, \(D,E,b\). Zero is reported exactly. Output is a dyadic mantissa and signed binary exponent. No access to \(F\) is required. The result permits a sum of polynomially many such pieces. If each \(p\) approximates the negative logarithm of a positive weight at integer points to \(2^{-b-5}\) absolute error, a few more internal bits suffice for the same relative guarantee on the original sum.

The proof uses [Lenstra's integer feasibility algorithm](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf), lattice basis reduction, [fixed-variable real feasibility as in Theorem 7.8](https://www.cs.columbia.edu/~rocco/Public/dds-khintchine-journal.pdf#page=33) and [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1 and the proof of Lemma 3.3(i)](https://arxiv.org/pdf/math/0410111#page=3) for exact polynomial summation. [Chen, Ma, Mao and Zhang §2.3.2](https://arxiv.org/pdf/2611.41067#page=9) spell out the unary degree dependence.

## A rational simplex

At each node reject lattice emptiness first. Use lattice coordinates in the affine hull, by solving integer equations via successive extended gcd and unimodular transformations. Dimension zero is a single term. Denote the current dimension by \(n>0\) and continue to write \(p,P,F\) for their restrictions. Obtain an integer \(c\) with \(\min_Pp\le c\le\min_Pp+1\) by real feasibility and bisection. Polynomial-bit coordinate bounds on \(P\) from its vertices give a polynomial-bit integer bound \(R\ge2+\sup_P|p|+E\) by absolute coefficient summation.

Let \(K_h=\{x\in P:p(x)\le c+h\}\) for integer \(h\ge8(E+1)\). We can compute a rational simplex \(S_h=v+T\Delta\subset P\), with \(\Delta\) the standard simplex, satisfying
\[
 K_h\subset v+T[-4,4]^n,\qquad
 p\le c+h+1+2E\quad\text{on }\operatorname{conv}(K_h\cup S_h).       \tag{1}
\]
Here and below the time bound depends polynomially on \(\log(2+h)\) for this construction.

Indeed contraction of \(P\) toward a minimizer of \(F\) by \(1/(4R)\) lies in \(K_h\), since \(F\) has range at most \(2R\) and \(\min F\le c+E\). Therefore the maximum absolute simplex determinant \(V\) for vertices in \(K_h\) is bounded below by \((4R)^{-n}\) times a nonzero absolute vertex simplex determinant of \(P\). This yields a lower bound of polynomial bit length. The bounding box gives an upper bound of polynomial bit length. Find a dyadic \(q\le V<2q\) by feasibility of determinant inequalities on \(n+1\) vertices in \(K_h\), requiring oriented determinant \(\ge q\).

Bisect the coordinates of a feasible tuple, preserving feasibility. From each final box choose a rational point of its intersection with the **linear** \(P\). The boxes can be made small enough that each \(p\)-value changes by at most 1 and the determinant changes by at most \(q/4\), also for every determinant replacing one point by any \(x\in P\). The derivative bounds needed here follow by absolute coefficient summation on the bounding box for \(P\), hence take polynomially many bisections. These rounded vertices form \(S_h\). For \(x\in K_h\), its barycentric coordinates have magnitudes at most \((2q+q/4)/(q-q/4)=3\) by the determinant ratios. Convexity of \(F\) on the hull gives the second assertion of (1).

## Lattice-free simplices and recursion

Fix \(N\ge1\) bounding the original number of points by the product of box side counts. Use
\[
 H=16(E+b+\lceil\log_2(N+1)\rceil+d+10).
\]
Try \(h=H,4H,16H,\dots\) up to and including the first \(h\ge 2R\), stopping on the first \(S_h\) with a lattice point. There are polynomially many tests. Any success supplies a witness of weight at least \(\exp(-c-h-1-2E)\). The mass outside \(K_{4h}\) is at most \(N\exp(-c-4h)\), hence at most \(2^{-b-8}/(d+1)\) times the witness weight.

A lattice-free \(S_t=v+T\Delta\) admits a computable nonzero integer covector \(z\) such that \(z\cdot K_t\) lies in an explicit rational interval \(I\) of length \(O_n(1)\). Indeed, LLL-reduce \(T^{-1}\mathbb Z^n\) with parameter \(3/4\), clearing denominators and restoring scale. Since \(\Delta\) contains the ball of radius \(1/(2n)\) centered at the vector with every coordinate \(1/(2n)\), nearest-plane rounding of the translated center fails to reach this ball. Its error bound \((\sum_i\|b_i^*\|^2)^{1/2}/2\) forces some Gram–Schmidt length \(>1/(n\sqrt n)\). The last length is at least \(2^{-(n-1)/2}\) times this. The vector \(b_n^*/\|b_n^*\|^2=T^\top z\) belongs to the dual lattice and has bounded norm. Use the interval given by the first box in (1).

* If all tests fail, the last \(K_t=P\). Recurse on the constant number of integer slices \(z\cdot x=j\) for \(j\in I\).
* If the first success has \(h>H\), the preceding \(S_{h/4}\) is lattice-free. Use its interval \(I\). Contracting \(K_{4h}\) toward an \(F\)-minimizer \(a\) by \(1/32\) lands in \(K_{h/4}\), since at the contracted point \(p\le c+2E+4h/32\le c+h/4\). Also \(a\in K_{h/4}\). Hence \(z\cdot K_{4h}\subset 32 I -31 I\), where the two interval variables vary independently. Recurse on the indicated integer slices of \(P\). All omitted points satisfy the tail bound.
* For success at \(H\), use the terminal calculation below.

At each descent restrict \(P\) by the slice equation and recompute the data. Depth is at most \(d\), children are disjoint, and bit growth stays polynomial by fixed depth. At any one depth the total discarded mass is at most the specified fraction of the original sum, because each witness belongs to its own disjoint node.

## Terminal calculation

Use \(S_{4H}=v+T\Delta\) from (1). In its normalized coordinates cover \([-4,4]^n\) by a disjoint rational grid of cells of side at most \(1/(8n(D+1)^2)\), assigning common faces consistently. Keep cells whose closures meet \(K_{4H}\) by real feasibility. Intersect them with \(P\). Strict linear inequalities can be converted to closed ones on integer points by clearing denominators. The number of cells is polynomial since \(d\) is fixed.

On the normalized hull \(C=\operatorname{conv}(K_{4H}\cup S_{4H})\) we have \(|p-c|\le5H\). Every point \(x\) in a retained cell is within sup distance \(\eta=1/(8n(D+1)^2)\) of some \(y\in K_{4H}\), all coordinates here normalized. A cube of sup radius \(r=1/(2n)\) about its center \(u=(r,\ldots,r)\) lies in \(\Delta\). Set \(\delta=\eta/r\). Then
\[
 (x+\delta u)/(1+\delta)
  =\big(y+\delta(u+(x-y)/\delta)\big)/(1+\delta)\in C.
\]
Thus \(p-c\) along the segment from \(u\) to this new point is a polynomial bounded by \(5H\) on \([0,1]\), evaluated at \(1+\delta\). Its magnitude is at most \(5H T_D(1+2\delta)\le 5H e\) for the Chebyshev polynomial \(T_D\). Indeed Lagrange interpolation at the extrema of \(T_D\) on \([-1,1]\) has alternating coefficient signs beyond 1, giving the first bound, and \(\cosh v\ge1+v^2/2\) gives the second. Degree zero is immediate. This controls points outside the curved sublevel without asking a lattice counter to accept nonlinear cuts.

Compute the sum of the Taylor polynomial for \(\exp(-(p-c))\) over each retained polytope exactly. For \(|p-c|\le A=16H\), a Taylor expansion through degree \(m-1\) in \(p-c\) has relative error at most \(e^{2A}(eA/m)^m\). Take \(m=16(A+b+10)\). The expanded polynomial has polynomial degree, coefficient sizes and number of terms by fixed dimension. Clearing denominators permits exact weighted lattice summation. All retained lattice values are positive. The common multiplier \(e^{-c}\) can be evaluated with relative error \(2^{-b-8}\) by approximating \(-c/\log2\) within \(2^{-b-12}\), taking the floor of this approximation, and evaluating the remaining bounded exponential. The series for \(-\log(1-1/2)\) and a polynomial number of guard bits suffice, since \(\log(2+|c|)\) has polynomial size as a numerical bound. Exact floor of the true value is unnecessary.

Combine the polynomially many positive scaled answers with guard bits. For \(J\) normalized terms drop those more than \(b+\lceil\log_2(J+1)\rceil+10\) exponents below the largest, then align the remaining mantissas, sum and round. The relative loss is bounded by \(2^{-b-8}\) before rounding. Together with the per-level tail bound and rounding to \(b+5\) significant bits this proves the claimed estimate.

## Consequence for affine factorial arguments

The dimension alone may be fixed. Permit an input list of multinomial rows, extra reciprocal factorials and exponential weights
\[
 W(x)=\prod_i\frac{s_i(x)!}{\prod_j u_{ij}(x)!}
      \prod_\ell\frac{1}{t_\ell(x)!}
      \prod_k w_k^{\lambda_k(x)},\qquad s_i=\sum_j u_{ij}.
\]
All factorial arguments are nonnegative affine integer forms on the rational polytope. The \(\lambda_k\) are affine integer forms and \(w_k>0\) rational. The forms and domain have binary data. Constant row offsets are additional fixed entries, with their factorials restored by a constant multiplier if desired. We also allow any supplied polynomially many such sums.

Take \(\phi(t)=t\log t-t\), with \(\phi(0)=0\). Replacing log factorials in \(-\log W\) by \(\phi\) gives a continuous convex function \(F\). Convexity of each \(\sum_j\phi(u_{ij})-\phi(s_i)\) follows from weighted Cauchy–Schwarz in positive coordinates, then continuity at zero. On integers \(|\log(t!)-\phi(t)|\le1+\log(t+1)\) by integral comparison. Let \(2^L\) bound all absolute form values, the number of factors and the numerator and denominator of each weight, with \(L\) polynomial in the input length.

For each argument partition its integer values into \(0\) and intervals \([A,2A-1]\) with \(A\) a power of two. For \(t\in[A,2A]\), use
\[
 q_A(t)=\log(2A)-\sum_{r=1}^{D-1}(1-t/(2A))^r/r
\]
with \(\log(2A)\) replaced by an accurate rational. Choosing \(D=O(L+b+1)\) large enough gives uniform error \(2^{-b-4L-20}\) for \(\log t\) by the geometric tail. Explicitly one may take \(D=b+4L+30\) and evaluate \(\log 2\) to an extra \(L+5\) bits. The same method after dyadic scaling handles \(\log w_k\). Summing the polynomials over all earlier bands and from \(A\) to the variable upper index gives a rational polynomial \(Q_A\) of degree at most \(D\) approximating \(\log(t!)\) on integer inputs. The power sums follow by telescoping finite differences, with polynomial bit sizes. Error is at most \(2^L\) times the per-log error. Replacing all logs in \(-\log W\) in this way gives the required lattice accuracy.

For real control refine any band with \(A-1<8D^2\) to integer singletons, since those arguments can be fixed on their cells. On longer bands the polynomial \(Q_A-(tq_A(t)-t)\) is bounded by \(O(L+1)\) at all integer points. Its supremum on the entire real interval is at most twice this bound. Indeed Markov's derivative bound is \(2D^2/(A-1)\) times the supremum, and a nearest integer is within \(1/2\). The derivative bound also follows up to a factor of two by taking the longer subinterval ending at a given point, applying the preceding Chebyshev interpolation argument to the endpoint derivative, and using \(T_D'(1)=D^2\). Thus on every real cell \(|p-F|\le E\) with \(E\) polynomial in the data and \(b\), for instance \(20(L+1)\) times one plus the number of factors and factorial arguments.

There are polynomially many joint cells even with input-length lists of forms. The interval boundaries use \(H'\) hyperplanes with \(H'\) polynomial. Each nonempty cell contains a face of the arrangement relative to \(P\), and no such face can belong to distinct cells. In fixed dimension there are \(O_d((1+H')^d)\) faces by the hyperplane insertion recurrence, including lower dimensional faces. Successive splitting and linear feasibility enumerate the nonempty intersections in polynomial time, with the same bound at every intermediate stage. Gaps between consecutive closed integer bands contain no lattice points. Applying the theorem to these disjoint cells proves the assertion.

For additional terms, require a polynomial-time construction of polynomially many rational cells partitioning the lattice points, each with an explicit polynomial of polynomial degree and bit size approximating the negative log to \(2^{-b-5}\) on lattice points, and the continuous convex promise for that polynomial. A coarse approximation alone is insufficient, as shown in the [review](ConvexCrit.md). [The reciprocal binomial construction](WeightHardness.md) explains the risk of discarding that condition.

One may multiply \(W\) by products of affine factors \(\ell^\nu\) with \(\ell\ge1\) on contributing integer points. Enforce these linear constraints first. For a rational affine form, clear a positive common denominator \(Q\) and apply the integer bands to \(Q\ell\). Subtract \(\nu\log Q\) from the log weight with extra guard bits for the exponent. For nonnegative binary \(\nu\), include \(-\nu\log\ell\) in \(F\) by convexity and in \(p\) by the same dyadic approximation with sufficiently many guard bits. For negative \(\nu\) of polynomially bounded magnitude, include the polynomial approximation in \(p\) and absorb \(|\nu|\log\max_P\ell\) in \(E\). The arrangement argument includes these forms as well. For [the direct entropy proof](Weighted.md), input-length lists also appear feasible by the same arrangement count, since an additional polynomial branching factor per recursion level is harmless at fixed depth.

## Arbitrary support with bounded nullity

The number of original variables can also grow if supplied equalities \(A y=\alpha\) leave a fixed nullity. Compute a Smith form \(U A V=S\) with unimodular multipliers by [Kannan and Bachem](https://epubs.siam.org/doi/abs/10.1137/0208040), as stated explicitly for rectangular matrices in [Theorem 4.2 here](https://msp.org/agt/2018/18-2/agt-v18-n2-p04-s.pdf#page=8). Check consistency and divisibility for \(S z=U\alpha\), substitute \(y=Vz\), and use the free coordinates of \(z\) as the fixed-dimensional lattice. This is a bijection and all transformed forms and constraints have polynomial bit size. Boundedness is preserved by injectivity of the substitution.

For example, take an arbitrary list of positive polynomial factors raised to binary powers, optionally multiplied by the exponential of another positive polynomial. Give each term a count variable. The columns of \(A\) consist of its exponent vector followed by its row indicator for a powered polynomial, or by zeros for an exponential term. The target combines the desired multidegree and all prescribed powers. Handle constant terms in the exponential by scalar multiplication first. Then the counts are bounded by the sum of the target entries. Whenever \(\dim\ker A\) stays bounded the relative approximation theorem applies, even when the numbers of terms, variables and powered factors grow. Independent parameter derivatives shift the requested counts, and a column deletion cannot increase nullity.
