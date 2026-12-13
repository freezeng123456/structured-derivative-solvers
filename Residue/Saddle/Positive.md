# Positive interactions beyond the small absolute-activity disk

Private proposed extension, 13 December 2026. This builds on [short-history compression](Succinct.md). It treats nonnegative activities and a complex neighborhood of them. The main issue is to keep the logarithmic error independent of a potentially exponential number of labeled vertices.

## Statement

Fix an integer \(k\ge1\), and a finite positive \(M\) satisfying
\[
 M<M_k=\frac{k^k}{(k-1)^{k+1}}\quad (k\ge2).
\]
For \(k=1\) take any fixed \(M\). Use arbitrary binary class sizes \(N_i\ge1\), any number \(d\) of classes, and rational activities \(x_a\ge0\), with \(2\le p_a=|a|\le k+1\). Assume
\[
                    \sum_a a_i x_a/N_i\le M\quad\text{for every }i.        \tag{1}
\]
Then
\[
 Z(t)=N![z^N]\exp\left(\sum_i z_i+t\sum_a x_a(z/N)^a\right)
\]
at \(t=1\) has a deterministic relative approximation scheme polynomial in binary input length and \(1/\epsilon\). This includes all normalized first coefficient gradients by shifts as in the [small-activity theorem](Succinct.md), changing the sign convention to positive. The claim also holds for Gaussian rational perturbations of the coefficients if the maximum over rows of \(\sum_a a_i|\Delta x_a|/N_i\) is below a sufficiently small constant depending only on \(M,k\).

Here \(M\) bounds the incident activity computed with replacement. The threshold is expressed in that parameter. [Song, Yin and Zhao](https://arxiv.org/abs/1503.05812) treat bounded maximum degree and common positive activity up to the tree uniqueness threshold. With uniform activity and maximum degree \(\Delta\), the direct sufficient condition here on an expanded simple hypergraph is \(\Delta x<M_k\), compared with \((\Delta-1)x<M_k\) there. The argument below concerns the dependence on binary class sizes and varying supports. The [comparison with explicit graphs](UnboundedPrior.md) discusses why a result on such graphs need not give the succinct bound.

## 1. Deletion and the reference value

Set \(b_{ia}=a_i x_a/N_i\). Interpret the labeled matching sum as in [the finite-count theorem](Theorem.md), with positive edge activity. At a history \(H\) of deleted vertices and a remaining vertex of color \(i\), let \(P_i(H)\) be the ratio of the partition function after also deleting that vertex to the partition function before. Deleting or matching the vertex gives
\[
 P_i(H)=\left(1+t\sum_{a:a_i>0} b_{ia}\,g_{ia}(H)
                              \prod_{l=1}^{p_a-1}P_{j_l}(H_l)\right)^{-1}. \tag{2}
\]
The word \(j_1,\ldots,j_{p_a-1}\) lists \(a-e_i\). Here \(H_l\) also deletes the current vertex and the preceding letters, and \(g_{ia}\) is the probability that independent uniform labeled draws of those colors avoid the original history, the root and all earlier draws. A term of zero probability is omitted. These are exactly the factors obtained by telescoping the ratios of the successive deletions.

Define \(r_i\) by dropping all deletions and taking \(g=1\) in (2), using \(r_j\) for every child. Thus
\[
 r_i=\frac1{1+t\sum_a b_{ia}r^{a-e_i}},\qquad
 S(t)=\sum_i N_i(r_i-1-\log r_i)+t\sum_a x_a r^a,\qquad G=\log Z-S.
\]
The branch starts at \(r=\mathbf1\). The stationarity calculation gives \(S'=\sum_a x_a r^a\). We will show that on a fixed complex neighborhood of \([0,1]\),
\[
                        |G|\le C d,\qquad |S|\le C\sum_i N_i,           \tag{3}
\]
with constants depending only on \(M,k\). A bound proportional to \(\sum_i N_i\) for both would be insufficient for the proposed running time.

## 2. A contractive coordinate

For real \(t\in[0,1]\), all messages are in \(I=[1/(1+M),1]\). Choose a smooth potential
\[
                   \Phi'(p)=\frac{1}{p\sqrt{1-p+\delta}}
\]
with a small fixed \(\delta>0\). Consider the map from the individual child potentials to the output potential. For one evaluation put \(w_e\ge0\) for the incoming edge coefficients including \(t,g\), \(m=\sum w_e\le M\), \(z_e\) for each product of child messages, \(v=\sum w_e z_e\), and \(p=1/(1+v)\). The sum of absolute partial derivatives is
\[
     \frac{p}{\sqrt{1-p+\delta}}\sum_e w_e z_e
                      \sum_{j\in e}\sqrt{1-p_j+\delta}.
\]
For \(\delta=0\) use the limiting value at \(v=0\). Pad a short product with unit entries for bounding the inner sum at zero regularization. Cauchy and arithmetic–geometric means give at most \(k\sqrt{1-z_e^{1/k}}\). The function \(z\sqrt{1-z^{1/k}}\) is concave on \([0,1]\) by differentiation. Jensen's inequality with \(y=(v/m)^{1/k}\) therefore bounds the derivative sum by
\[
                 k\sqrt{\frac{M y^k}{1+M y^k}(1-y)}.
\]
The bound is zero for an empty sum. For \(k=1\) its maximum is strictly below one at fixed finite \(M\). For \(k\ge2\) it is below one exactly when the maximum of \(M y^k(k^2(1-y)-1)\) is below one. The maximum occurs at \(y=(k-1)/k\) and has value \(M/M_k\). Positive regularization adds at most \(k\sqrt\delta\) to the original derivative bound. Hence choose \(\delta>0\) giving strict contraction.

These estimates extend with a common factor \(\xi<1\) to a closed convex tube about \(\Phi(I)\), with \(t\) in a fixed open tube about \([0,1]\) and the stated small perturbations. Here are the uniformity details. The potential and inverse are analytic on neighborhoods of the compact intervals since their derivatives are finite and nonzero there. Products have at most \(k\) entries. Each term and its first two derivatives change continuously on these fixed boxes, and all sums of their absolute contributions are bounded by constants times the total absolute incident activity. The denominator in (2) stays away from zero by comparison with a real point. The derivative bound thus changes by \(O_{M,k,\delta}(\text{tube widths}+\text{perturbation})\), independently of the number of terms. First shrink the message tube to retain strict contraction. Then shrink the parameter tube and perturbation so the displacement of real-input outputs is less than \(1-\xi\) times the message radius. The maps preserve the message tube. This also applies with edge weights multiplied by any factors in \([0,1]\).

Uniform fixed-point iteration now gives analytic \(r\). Induction in (2) gives bounded messages and nonvanishing of every finite partition function, since the denominator is nonzero at each deletion. All logs are continued from zero. We work inside this tube in the remainder.

## 3. The cost of a missing edge

Freeze \(t\) in the tube. In bounds below use absolute values of the possibly perturbed \(x_a\). Set
\[
 U_{ij}=\sum_a \frac{a_i |x_a|}{N_i}(a_j-\delta_{ij}),\qquad
 D_i(h)=\max_{|H|\le h}|\Phi(P_i(H))-\Phi(r_i)|.
\]
The maximum considers only histories with an available root. The row sums of \(U\) are bounded by a constant. Also \(N_iU_{ij}=N_jU_{ji}\). The union bound on the sequential draws gives total omitted input bounded by
\[
 f_i(h)=\min\left(C_0,\ (h+k+1)\sum_j U_{ij}/N_j\right).
\]
Choose \(C_0\) at least the maximum absolute row activity. Consequently \(\sum_i N_i f_i(h)\le C d(h+1)\). This uses the weighted symmetry of \(U\), and holds even if entire edge types cannot fit.

Use the full update with all its occurrences and replace the child inputs on unavailable edges by the reference messages. Dropping their weights or decreasing other weights by \(1-g_{ia}\) has cost \(O(f_i(h))\) by bounded derivatives. Compare the full update on actual children with that on reference children along the straight segment in potential coordinates. Maximizing separately at each row gives a nonnegative matrix \(Q(h)\) with
\[
 D(h)\le C f(h)+Q(h)D(h+k),\qquad
 \sum_j Q_{ij}(h)\le\xi,\qquad Q_{ij}(h)\le C U_{ij}.              \tag{4}
\]
The entries are integrals of absolute derivatives on the segment for a maximizing history. Occurrences of a given color are grouped *after* taking absolute values. In particular the weighted column sums \(\sum_i N_i Q_{ij}/N_j\) have a fixed upper bound \(C_1\), possibly larger than one.

## 4. From a high moment to the needed first moment

Choose a fixed integer \(l>2\) so large that \(C_1\xi^{l-1}<1\). For nonnegative \(a,b\) use \((a+b)^l\le(1+\gamma)b^l+C_{l,\gamma}a^l\) with small enough \(\gamma>0\). Since \(f_i\) is bounded and \((Qv)_i^l\le\xi^{l-1}\sum_j Q_{ij}v_j^l\), (4) implies
\[
 B_l(h):=\sum_i N_i D_i(h)^l
            \le C_l d(h+1)+\theta B_l(h+k),\qquad \theta<1 .
\]
Iterate to infinity. The messages are bounded and the graph is finite, so the last term vanishes even though \(\sum N_i\) may be very large. This yields \(B_l(h)\le C'_l d(h+1)\).

For the first moment expand the full map at the reference inputs. Put \(s_i=|1-r_i+\delta|^{1/2}\). The sum of the absolute derivatives of occurrences of color \(j\) there is
\[
 T_{ij}=\frac{s_j}{s_i N_i}
         \sum_a a_i(a_j-\delta_{ij})|t x_a r^a|.
\]
In particular \(\pi_i=N_i s_i^2\) obeys \(\pi_i T_{ij}=\pi_j T_{ji}\). These weights are uniformly comparable to \(N_i\), and \(T\) has row sums at most \(\xi\). The quadratic remainder yields
\[
 D_i(h)\le C f_i(h)+\sum_j T_{ij} D_j(h+k)
                                +C\sum_j U_{ij}D_j(h+k)^2.          \tag{5}
\]
Indeed a second derivative along the segment acts either within a product of bounded size or on two copies of the aggregate input. The first case costs at most a constant times the sum of squared displacements weighted by incident activities by \(2ab\le a^2+b^2\). The second costs the same by weighted Cauchy and the bounded total incident activity. All scalar outer derivatives are bounded on the tube.

Sum (5) with weights \(\pi_i\). Use \(z^2\le \nu z+\nu^{2-l}z^l\) with fixed \(\nu>0\) small enough to absorb the extra first-moment coefficient into the gap \(1-\xi\). Weighted column sums of \(U\) are bounded also in these weights. The high-moment bound then gives
\[
 \sum_i\pi_i D_i(h)\le C d(h+1)+\theta'\sum_i \pi_i D_i(h+k),\qquad
 \theta'<1 .
\]
The same iteration proves \(\sum_i N_i D_i(h)\le C d(h+1)\). Using only a sup-norm estimate here would introduce the total population into (3).

## 5. From messages to the log and the algorithm

Mark one edge of any composition \(a\) in the derivative \(Z'/Z\). Its contribution is \(x_a\) times a probability of selecting distinct vertices, times the subsequent deletion ratios. In \(S'\) that product is replaced by \(r^a\). All factors are uniformly bounded. The omission probability is at most \((k+1)\sum_j a_j/N_j\), and telescoping the other factors costs at most \(C\sum_j a_j D_j(k+1)\). Thus
\[
 |G'|\le C\sum_a |x_a|\sum_j a_j\left(N_j^{-1}+D_j(k+1)\right)\le C'd .
\]
Integration from zero in the convex tube gives (3). The bound on \(S\) follows directly from the stationary derivative.

For clarity, an explicit continuation step reduces (3) to short polynomials at zero. There is a fixed rational polynomial \(P\) with nonnegative coefficients, \(P(0)=0,\ P(1)=1\), mapping a disk \(|z|\le\rho,\ \rho>1\), into the tube. Indeed use \(\log(1/(1-az))/\log(1/(1-a))\) for a rational \(a<1\) sufficiently close to one on radius \((1+1/a)/2\). Its imaginary part has numerator bounded by \(\pi/2\), and the real numerator lies between \(-\log 2\) and \(\log(2/(1-a))\). Truncate the series uniformly and divide by its truncated value at one. This is the standard logarithmic change of variables for analytic interpolation. The tube constants and polynomial can be chosen once for fixed \(M,k\), with slack.

Compute \(S(P(z))\) through \(K=O_{M,k}(\log(2n/\epsilon))\) by the stationary series. Compute \(G(P(z))\) through \(H=O_{M,k}(\log(2d/\epsilon))\). By (3) and the geometric coefficient tail, both truncation errors at one are below \(\epsilon/32\) with sufficiently large constants. The latter truncated value equals \(\sum_{j=1}^H c_j[t^j]G\) with \(c_j=\sum_{l=0}^H [z^l]P(z)^j\in[0,1]\).

To compute it use [the deletion circuit and averaging proof](Succinct.md) with one activity degree per edge, the positive sign in \(Z\), and histories of length at most \((k+1)H\). In absolute values the signed recurrence has the same bounds. To bound its rational mass choose a fixed rational \(0<\sigma<1\) so that the activities scaled by \(\sigma\) satisfy the small-activity test there, for instance \(R=2,s=1\) and \(2\sigma\,2^{k+1}(M+1)<1\). At activity degree \(j\) the maximal length, and the cost of the sole deficit leaf, are now at most \((k+1)j\). The Euler factor in the root is one per marked edge in place of \(p_a\), which only decreases the majorant. The same mass proof bounds the sum for the scaled activities by \(d\,\mathrm{poly}(H)\,2^{O(H)}\). Restoring scale and the factors \(c_j\) costs at most \(\sigma^{-H}\). The count vectors in the inner-product oracle have total at most \((k+1)H\) with at most \(2(k+1)H+2\) tracked coordinates, still \(2^{O_k(H)}\) states. Use the averaging precision for an additional log error below \(\epsilon/32\). Rational arithmetic and scaled output follow as in the linked bit argument. The bounds are polynomial for fixed \(k,M\). They do not give a polynomial uniform in the gap \(M_k-M\) or in unbounded \(M\) for pairs.

For \(k=1\), an [independent pair argument](PairCrit.md) uses reversal of deletion paths and gives estimates on a larger complex domain. The proof here needs neither a special pair identity nor a maximum-degree restriction on the expanded hypergraph.

