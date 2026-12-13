# Relative approximation with binary multiplicities and arbitrary interaction supports

Private proposed theorem, 13 December 2026. The [finite-count inequality](Theorem.md) motivated the algorithm. This proof uses the elementary deletion recurrence directly. The deterministic compression step uses [Yin and Zhang, §2.2, Proposition 4](https://arxiv.org/pdf/2611.41741#page=6). Their history representation and measure for estimating graph ratios motivate the construction below.

## Theorem

Let \(N_i\ge1\) be integer derivative orders, \(n=\sum_i N_i\). Write \(p_a=\sum_i a_i\ge2\) for the degree of a listed interaction. Take
\[
 Z=N![z^N]\exp\left(\sum_i z_i-\sum_a x_a (z/N)^a\right).
\]
The dimension, number of interactions, orders and degrees can all vary. The input lists the nonnegative exponents and positive orders in binary and the real and imaginary parts of the \(x_a\) as binary rationals. Fix constants \(R>1,\ 0<s\le1\) and put \(q=1+s\). Assume just the incident activity bound
\[
               R\sum_a a_i |x_a|q^{p_a}\le sN_i\qquad(1\le i\le d).        \tag{A}
\]
This is a promise. One need not decide comparisons of unbounded sums of radicals. There is a deterministic algorithm polynomial in **binary input length and \(1/\epsilon\)** returning a scaled complex dyadic approximation with error \(\le\epsilon |Z|\), for rational \(0<\epsilon<1\). In particular \(Z\ne0\). The algorithm has no density, degree, treewidth or nullity parameter in its polynomial exponent. The constants depend on the fixed margin. Dependence polynomial in \(1/\epsilon\) can be exponential in the requested number of bits.

For a more natural input \(\exp(\sum c_i z_i+\sum w_a z^a)\) with nonzero Gaussian rational linear coefficients, put \(x_a=-w_a(N/c)^a\) and multiply the result by \(c^N\). Very high degrees can be discarded **before** forming \(x_a\), as shown below. Arbitrary parameter derivatives with respect to the linear and higher coefficients in this unnormalized form multiply the exponential by a monomial \(z^b\). The resulting mixed derivative is \((N)_b\) times the value for orders \(N-b\), or exact zero if \(b\nleq N\). Remove coordinates with order zero. The ratio \(a_i |x_a|/N_i\) for \(a_i>0\) is proportional to \(N^{a-e_i}\). It can only decrease under shifts, so the promise is inherited. The case of no active coordinates is direct. For partials of the normalized form with multiplicities \(k_a\), use \(b=\sum k_a a\), also multiply by \((-1)^{\sum k_a}N^{-b}\), and use \(x_a((N-b)/N)^a\) as the new activities. The large scalar powers can be evaluated by scaled repeated squaring. These observations give every first parameter gradient, or any specified higher parameter partial, in polynomial time. This does not treat tied parameters whose derivatives can combine several shifts with cancellation.

A second interpretation is the matching sum on a hypergraph of colored vertices. Color \(i\) has \(N_i\) indistinguishable copies for purposes of the input. Each actual subset of composition \(a\) has weight \(-x_a a!/N^a\). Expanding this graph may require exponentially many vertices.

## 1. The extensive part

Use the activity marker \(x_a t^{p_a}\). Define the formal series
\[
 r_i=1+\frac1{N_i}\sum_a a_i x_a t^{p_a}r^a,\quad
 S=\sum_i N_i(r_i-1-\log r_i)-\sum_a x_a t^{p_a}r^a,\quad
 G=\log Z(t)-S.
\]
The fixed point makes the displayed expression for \(S\) stationary in \(r\), so \(-tS'=\sum_a p_a x_a t^{p_a}r^a\).

Choose a constant \(s/R<s'<s\) and set \(q'=1+s'\), \(\tau=q/q'>1\). Replacing \(x_a\) by \(|x_a|\) gives a nonnegative majorant for \(r\), whose iteration from one at \(\tau\) stays below \(1+s/R<q'\) by (A). The absolute coefficient norm of \(S\) at \(\tau\) is at most \(s'n/2\), by summing \(N_i(r_i-1)\) in that majorant and integrating with degrees at least two. Below we prove that the corresponding norm of \(G\) is at most \(Cd\) with a constant depending only on the margin.

Choose \(H=O(1+\log(d/\epsilon))\) and \(K=O(1+\log(n/\epsilon))\), both at least two, so \(Cd\tau^{-H-1},s'n\tau^{-K-1}/2\le\epsilon/64\). Fixed rational bounds on the constants suffice. Compute \(S\) through degree \(K\) by ordinary rational truncated series for \(r\) and the derivative above. Each coefficient uses earlier degrees only. This has polynomial cost in input length and \(K\). The common denominator can be taken as a product of all interaction denominators and the \(N_i\), raised to power \(K\), multiplied by \(K!\) for the integration. Absolute coefficients of all truncated products have polynomial bit length by the majorant, including products of at most \(K\) series. Skip terms of degree above \(K\) in advance. Thus even for the unnormalized input there is no need to form powers with exponents greater than \(\max(K,H)\) in the two series calculations.

## 2. An arithmetic circuit over short deletion histories

Retain degrees through \(H\) for \(G\). A history \(b\) is a vector of nonnegative deletion counts, with length \(|b|\). For a word \(L=(j_1,\ldots,j_l)\) of colors write
\[
     \Pi_L(b)=\prod_{v=1}^l Y_{j_v}\Big(b+\sum_{t<v}e_{j_t}\Big),\qquad
     r^L=\prod_{v=1}^l r_{j_v}.
\]
Let \(L(a)\) list the \(a\) occurrences in fixed order, and \(L_i(a)\) the corresponding list for \(a-e_i\). Put
\[
 \begin{split}
 g_i(b)&=\max(0,1-b_i/N_i),\\
 Y_i(b)&=g_i(b)+\sum_{a:a_i>0}\frac{a_i x_a t^{p_a}}{N_i}
                    Y_i(b)\Pi_{L_i(a)}(b+e_i),\\
 E_i(b)&=N_i\big(r_i-Y_i(b)\big).
 \end{split}                                                        \tag{B}
\]
To see this, take the matching sum after deleting the listed vertices. For a specified available vertex of color \(i\), divide the sum after deleting it by the sum before deletion. Splitting the denominator according to the edge containing this vertex gives a reciprocal with constant term one. Each incident edge of composition \(a\) contributes a factor \(-a_i x_a t^{p_a}/N_i\) times a product of the remaining fractions and subsequent deletion ratios. This follows by choosing the other vertices successively, dividing their ordered choices by \((a-e_i)!\). The ratios telescope along these choices. Multiplying the original ratio by its own remaining fraction \(g_i\) gives \(Y_i\) and clearing the reciprocal gives (B). The extension beyond an exhausted class does not change a term since the first exhausted factor vanishes. It bounds the leaf functions on all histories.

Take the product difference \(r^L-\Pi_L(b)\) by telescoping, with preceding factors \(Y\), the selected factor \(E_j/N_j\) at its corresponding history, and remaining factors \(r\). Then
\[
 \begin{split}
 E_i(b)&=\min(b_i,N_i)+\sum_a a_i x_a t^{p_a}
     \big(r^a-Y_i(b)\Pi_{L_i(a)}(b+e_i)\big),\\
 [t^h]G&=\frac1h[t^h]\sum_a p_a x_a t^{p_a}
                     \big(r^a-\Pi_{L(a)}(0)\big),\qquad h\ge1 .        \tag{C}
 \end{split}
\]
Omit terms with \(a_i=0\) in the first line. In that line telescope the word starting with \(i\). For the second line, marking one edge in \(Z\) gives \(\partial_{x_a}\log Z=-t^{p_a}\Pi_{L(a)}(0)\) by the same ordered choices and telescoping. Apply Euler differentiation in \(t\). This form never multiplies a small numerical difference by a large multiplicity.

Construct a scalar circuit extracting each requested coefficient. A gate denotes a function of \(b\). A wire may evaluate a child at \(b+c\) for a fixed nonnegative prefix \(c\). Addition concatenates possibilities, and multiplication is binary. Every product of \(p\) series for a term at degree \(h\) requires assignments of nonnegative degrees totaling \(h-p\), at most \(2^h\) assignments. Use balanced binary products or successive multiplication, keeping a node for each intermediate product. Share the gates for a color, coefficient degree and history length. There are polynomially many gates since \(2^H\) is polynomial in \(d/\epsilon\). Every downward path starts at zero and appends a total of at most \(H\) letters, since a step consumes \(p_a\) degrees and appends at most \(p_a\) letters. The coefficient of degree zero is a single bounded function times a scalar. For any one expanded summand at degree \(h\), the number of history-dependent leaves is at most \(h+1\), since a step of cost \(p\) creates \(p\) children whose degrees sum to \(h-p\). This also bounds the number of leaves for partial products by \(H+1\).

## 3. Why the cost is independent of the largest multiplicity

We bound the sum of magnitudes in the expanded circuit before exploiting cancellations. At \(t=\tau,\ |x_a|\) write \(r\) for the positive majorant of Section 1, \(F\) for its fixed-point map and \(J=F'(r)\). Put \(u=q'\mathbf1-r\). Convexity along \(u\ge0\) gives
\[
 Ju\le F(q'\mathbf1)-r\le u-(s'-s/R)\mathbf1
                    \le \lambda u,\qquad \lambda=s/(Rs')<1 .
\]
Here \(s'-s/R\le u_i\le s'\). In the expansion of (C) every nonzero summand in the correction has exactly one leaf \(\min(b_i,N_i)\), all other leaves being \(g\)'s or ones. At degree \(h\) the former leaf is at most \(h\), canceling the \(1/h\) at the root.

Replace that leaf by one, all \(g\)'s by one, and all weights by their absolute values. Ordinary \(Y\) and \(r\) products are then bounded using \(r\). The deficit majorant satisfies \(e=\mathbf1+A e\), where
\[
 A_{ij}=\frac1{N_j}\sum_a a_i a_j |x_a|\tau^{p_a}r^{a-e_j}
       =\big(\operatorname{diag}(r)J^\top\operatorname{diag}(r)^{-1}\big)_{ij}.
\]
In \(r^{a-e_j}\) here \(e_j\) denotes a unit multi-index. The factor \(a_j\) counts all possible positions of the one deficit, including the parent. For \(v_i=u_i/r_i\) one has \(v^\top A\le\lambda v^\top\), with \(\max v_i/\min v_i\le q's'/(s'-s/R)\). Consequently \(e=\sum_{l\ge0} A^l\mathbf1\) is finite. At the root \(p_a=\sum_i a_i\) gives an upper bound \(\mathbf1^\top A e\le Cd\), for instance \(C=q's'/((s'-s/R)(1-\lambda))\). This proves the asserted absolute coefficient bound for \(G\). Exponentiating the convergent formal identity at \(t=1\) proves nonvanishing.

For exact rational compression, split each complex scalar into nonnegative rational weights times phases from \(\{1,-1,i,-i\}\). Normalize the degree-zero deficit leaf as \(H\) times \(\min(b_i,N_i)/H\). Give each bounded leaf mass one, add masses at a sum, and multiply them at a product, including scalar magnitudes on wires. Let \(W\) be the mass of the circuit summing the correction coefficients at \(t=1\) through \(H\). Splitting each activity costs at most \(\sqrt2\) and each expanded summand uses at most \(H\) activities. The previous bound gives \(W\le H2^{H/2}Cd\), polynomial in \(d/\epsilon\). The actual rational masses are computed bottom up without expanding the circuit. Remove zero-mass gates. If \(W=0\), the truncated correction vanishes.

## 4. Compressing all histories deterministically

Divide every gate by its mass. A sum now takes a convex combination with possible fourth-root phases on its wires. A product multiplies bounded children. Model the computation by starting one visit at the root. At a sum choose a child with that convex probability. At a product visit both children. Each wire appends its fixed prefix. Write \(\mu_v\) for the resulting expected counting measure of histories at gate \(v\), including multiplicity of visits, and \(m_v\) for its total. It is defined by the original circuit alone. Ignore gates with \(m_v=0\).

The expected total number \(V=\sum_v m_v\) is polynomial. Indeed a realized expansion selects one summand at each sum, and has at most \(H+1\) terminal leaves ignoring scalar-only gates by the degree argument in Section 2. Every path has length bounded by the circuit size. Scalar factors can be kept on wires.

An atom at a gate is a phase times a product of at most \(H+1\) bounded functions of the form
\[
 g_j(b+c),\qquad \min(b_j+c_j,N_j)/H
\]
or constants one. The functions are evaluated only on histories reachable at that gate, with the offsets dictated by downstream wires. Appending a prefix shifts offsets. Products concatenate lists. The same degree budget applies to a list obtained by choosing any one summand at a compressed descendant. The algorithm retains an average of at most \(M\) atoms at each gate. Before compression, a binary product combines at most \(M^2\) pairs and a sum concatenates its children's lists with rational weights. Arbitrary product arities must be implemented by binary multiplications.

Let \(f=\sum_j p_j f_j\) be the resulting convex combination of atoms at a gate. Under \(\mu_v/m_v\), replace it by an equal-weight average of \(M\) of those atoms with \(L^2\) error \(\le M^{-1/2}\). For completeness, from a partial sum \(A\) of length \(l-1\), choose the \(f_j\) minimizing \(\|A+f_j-lf\|_2^2\). Averaging over \(p_j\) would give at most \(\|A-(l-1)f\|_2^2+1\), since every atom has modulus at most one. Induction proves the claim also in a complex Hilbert space. This is the deterministic averaging argument of [Yin and Zhang, Algorithm 1](https://arxiv.org/pdf/2611.41741#page=6).

**Computing the inner products.** For two candidate atoms track just the union of the colors on their lists, at most \(2H+2\) coordinates. Propagate the visits from the root through the circuit, recording the count vector on those colors. This is a linear propagation of rational masses, splitting according to sum probabilities and copying to both children at products. The total length never exceeds \(H\), so there are at most \(\binom{3H+2}{H}=2^{O(H)}\) states per gate. Evaluate the two shifted products at the target gate, conjugate the first, sum against the masses and divide by \(m_v\). This computes their exact inner product with no explicit list of all deletion histories. The tracked set may differ between pairs.

Normalized gate functions, including the compressed ones, have modulus at most one. A product error is bounded by the sum of its child errors and a sum error by the convex average. Unrolling these inequalities to the root charges each local compression exactly by its visit measure, whose \(L^1\) cost is at most \(m_v/\sqrt M\). Thus the unnormalized error is at most \(WV/\sqrt M\). Take \(M=\max(1,\lceil(64WV/\epsilon)^2\rceil)\).

## 5. Bit model and output

Every initial mass and every normalized wire has polynomial bit length. In an expanded term the number of scalar factors is polynomial in the circuit size and \(H\) by the same path and leaf bounds. A product of denominators of all raw rational wire multipliers, including the transformed activities, the inverse color counts and the Euler factors, raised to this polynomial bound clears the terms, and the logarithm of their number is polynomial by recording choices at visits. This argument also applies to each intermediate mass. The probabilities on paths are fixed rationals. A product of all wire denominators clears the contributions of every path since the circuit is acyclic. The count functions have denominators among \(H,N_i\), raised to at most \(2H+2\) in inner products. Compressed lists store only phases, offsets and equal weights. Exact greedy comparisons therefore use polynomial-bit rationals, including divisions by nonzero visit masses. All the work is polynomial in the stated parameters.

The computed log differs from \(\log Z\) by at most \(3\epsilon/64\). To exponentiate a rational log \(w\), reduce by a power of two \(2^l\) to modulus at most one and use Taylor approximation there followed by \(l\) scaled complex squarings. Here \(l=O(1+\log n)\) by the bounds above. Rounding each nonzero complex result on a common binary scale to relative error \(O(\epsilon 2^{-l}/64)\) is sufficient because the multiplicative errors have total multiplicity at most \(2^{l+1}\). This needs polynomial mantissa bits and a signed exponent of polynomial bit length. Multiplying by \(c^N\) uses the same guard-bit argument with a total of \(O(n)\) multiplicities. For shifted targets obtain the falling-factorial prefactor from differences of log factorials by [dyadic power sums](../Fiber/BitReview.md). Use a few additional guard bits for all scalar operations. These budgets give the asserted relative error.

## Scope of the improvement

The short truncation applies only to the correction. The extensive part may require a degree proportional to the binary length of the orders. Running the history procedure to that full degree would lose the succinct bound. The two parts have different failure modes, and we have proved a bit-cost statement. The polynomial exponents and compression sizes may be large. The [interval implementation](README.md) uses a separate large-multiplicity calculation on a restricted family. It does not implement this general compression algorithm.

