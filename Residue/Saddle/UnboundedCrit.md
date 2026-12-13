# Binary multiplicities and unbounded interaction degrees

Independent internal mathematical audit, 13 December 2026. I find the deterministic approximation claim valid as a promise result. The following argument also covers binary interaction degrees. It uses the first row condition of [Theorem.md](Theorem.md). It does not require the determinant identity, a second row condition, a fixed degree bound or a diffuse-entry assumption. This is a proof review, with no priority or practical runtime claim.

## Statement

Let \(N_i\ge1\) be binary integers, \(n=\sum_{i=1}^d N_i\), and let a finite explicit list give Gaussian rationals \(x_a\) with binary nonnegative exponent vectors \(a\) of degrees \(p_a=|a|\ge2\). For fixed \(R>1,\ 0<s\le1,\ q=1+s\), assume
\[
 \frac1{N_i}\sum_a a_i |x_a|q^{p_a}\le s/R\qquad(1\le i\le d).
 \tag{1}
\]
Then for rational \(0<\epsilon<1\) a deterministic algorithm in time polynomial in the binary input length and \(1/\epsilon\) returns a complex dyadic mantissa and signed binary exponent representing \(\widehat Z\) with
\[
 |\widehat Z-Z|\le\epsilon |Z|,\qquad
 Z=N![z^N]\exp\left(\sum_i z_i-\sum_a x_a(z/N)^a\right)\ne0 .
\]
The promise avoids exact threshold decisions for sums of square roots. Polynomial time here allows large fixed powers of \(d/\epsilon\) depending on the slack. The common binary exponent matters when the magnitude is exponentially large or small in \(n\).

## Marker, histories and the source of cancellation

Use the marker \(x_a\mapsto t^{p_a}x_a\) throughout. Write \(Z(t)\) for the result and define the formal branch
\[
 r_i=1+\sum_a t^{p_a}\frac{a_i x_a}{N_i}r^a,\qquad
 S(t)=\sum_i N_i(r_i-1-\log r_i)-\sum_a t^{p_a}x_a r^a .
\]
Stationarity in \(r_i\) gives \(tS'=-\sum_a p_a t^{p_a}x_a r^a\). The total marker degree counts all slots, including the distinguished edge.

For a deletion history let \(b\) denote its nonnegative count vector, \(\ell=|b|\). Use the bounded continuation
\[
 y_i(b)=\max(0,1-b_i/N_i).
\]
For a requested parent \(i\) and incident \(a\), order its slots \(j_1=i,j_2,\ldots,j_p\) with \(p=p_a\), and put \(c_k=\sum_{l<k}e_{j_l}\). Use a fixed order for each incident pair. For a distinguished edge outside the recursion choose any fixed order, independently. Define
\[
 Y_i(b)=y_i(b)+
       \sum_{a:a_i>0}t^p\frac{a_i x_a}{N_i}
                  \prod_{k=1}^{p}Y_{j_k}(b+c_k),\qquad
 M_a=\prod_{k=1}^{p}Y_{j_k}(c_k).
 \tag{2}
\]
In the first formula the first factor is \(Y_i(b)\) itself, with no new deletion. The marker determines the series recursively by degree.

Here is a verification of the physical meaning. Expand \(Z(t)\) as the matching sum on \(N_i\) distinct vertices of color \(i\), with each subset of composition \(a\) weighted by \(-t^p x_a a!/N^a\). The number of matchings with type counts \(m_a\) is \(\prod_i (N_i)_{\underline{\sum_a a_i m_a}}/\prod_a (m_a! (a!)^{m_a})\), which gives the claimed expansion. At a legal history, if a vertex of color \(i\) remains, \(Y_i\) is the fraction remaining times the ratio of partition functions after and before deleting a fixed such vertex. Indeed, split on its incident edge, order the other slots, and telescope successive deletion ratios. The factor \(a!/(a-e_i)!=a_i\) accounts for the choice of root slot. Rearranging the reciprocal gives (2). If a color is exhausted, (2) gives zero for its message by induction in degree. Any impossible list has a first exhausted slot, so values beyond it have no effect. This also covers types that fit nowhere. Marking an edge in the matching sum gives
\[
 t(\log Z)'=-\sum_a p_a t^p x_a M_a .
\]

Write \(\Delta=\log Z-S\) and \(E_i(b)=N_i(r_i-Y_i(b))\). In each ordered product replace positions from left to right, so the other factors in term \(k\) are
\[
 U_k(b)=\prod_{l<k}Y_{j_l}(b+c_l)\prod_{l>k}r_{j_l}.
\]
The two exact recurrences are
\[
\begin{aligned}
 E_i(b)&=\min(b_i,N_i)+
   \sum_{a:a_i>0} t^p\sum_{k=1}^p
       \frac{a_i x_a}{N_{j_k}} E_{j_k}(b+c_k) U_k(b),\\
 t\Delta'&=\sum_a t^p\sum_{k=1}^p
       \frac{p x_a}{N_{j_k}} E_{j_k}(c_k) U_k(0).
\end{aligned}
\tag{3}
\]
Both the same-history factor \(k=1\) and all repeated slots must be included. In particular the denominator is the population of the selected factor. Every fully expanded term of \([t^h]\Delta\) contains exactly one terminal \(E\) source. Its history length is at most \(h\), since every appended block costs at most the marker degree of its edge. The factor \(1/h\) in recovering the coefficient from \(t\Delta'\) therefore pays for that source even when it is bounded by its entire history length. This observation controls the mass before any numerical cancellation.

## A single majorant for the tail and the compressed circuit

Choose fixed rational constants \(c>1,\ 0<b_0,\ s',\ \tau>1\) with
\[
 cs/R<b_0<s'<s,\qquad \tau(1+s')\le q .
\]
Only \(c,\tau\) need exceed one. Set \(q'=1+s'\), \(\delta=s'-b_0\), \(\lambda=b_0/s'<1\). Replace each nonzero \(x_a\) for bounding purposes by a positive rational \(m_a\in[|x_a|,c|x_a|]\). Such a number is obtained by clearing the real and imaginary denominators, multiplying the numerator pair by a fixed integer \(J_0\ge1/(c-1)\), rounding its Euclidean norm up to the next integer by integer square root, and dividing by \(J_0\) and the common denominator. Omit zeros. The exact phase multiplier \(x_a/m_a\) has rational components and modulus at most one.

Define the positive map and solution
\[
 F_i(z)=1+\sum_a a_i \tau^{p_a}m_a z^a/N_i,\qquad
 w=F(w),\quad w=\lim_{k\to\infty} F^k(\mathbf1).
\]
Since \(F(q'\mathbf1)\le(1+b_0)\mathbf1\), monotone iteration gives \(1\le w_i\le1+b_0\). This is the sum of the nonnegative series for \(r\) at the majorant data by monotone convergence of the formal iterations. It also bounds \(Y\) termwise in the corresponding expansion with \(y_i\) replaced by one. The stationary derivative and integration from zero give
\[
 \sum_{h\ge1}\tau^h |[t^h]S|
 \le \frac12\sum_a p_a \tau^{p_a}m_a w^a
 =\frac12\sum_i N_i(w_i-1)\le nb_0/2.
 \tag{4}
\]
Indeed each integrated summand has total degree at least two.

Let \(J=F'(w)\), \(u=q'\mathbf1-w\), \(v_i=u_i/w_i\). The nonnegative Taylor coefficients on the ray from \(w\) to \(q'\mathbf1\) give
\[
 Ju\le F(q'\mathbf1)-w\le u-\delta\mathbf1\le\lambda u,
 \qquad \frac{\delta}{1+b_0}\le v_i\le s' .
\]
Set
\[
 A_{ij}=\sum_{a:a_j>0}\frac{a_i a_j}{N_j}\tau^{p_a}m_a w^{a-e_j}
       =\big[\operatorname{diag}(w)J^\top\operatorname{diag}(w)^{-1}\big]_{ij}.
\]
Thus \(v^\top A\le\lambda v^\top\). This orientation controls the reversed denominators in (3), even for highly unequal classes.

Replace each terminal deficit by one, all other terminal values by one, all activities by \(m_a\), and use \(t=\tau\). The resulting deficit sum is \(e=\sum_{k\ge0}A^k\mathbf1\), by expanding the unique path of deficit factors. Ordinary factors off that path sum to the corresponding \(w_i\). The exterior marked edge has coefficient \(p_a\), giving the row vector \(\mathbf1^\top A\) because \(\sum_i a_i=p_a\). The length bound following (3) now yields
\[
 \sum_{h\ge1}\tau^h |[t^h]\Delta|
 \le \mathbf1^\top A e
 \le C d,\qquad
 C=\frac{(1+b_0)s'}{\delta(1-\lambda)} .
 \tag{5}
\]
The same bound holds for the sum of the absolute **syntactic weights** of all expanded terms when each terminal deficit is assigned its history length and other leaves have weight one, with the exterior \(1/h\) retained. Nonnegativity permits all majorant rearrangements. Equations (4)–(5) prove convergence. Exponentiating the formal logarithm proves \(Z(t)\ne0\) throughout \(|t|<\tau\) and by continuity on the boundary.

Choose \(H,K\ge2\) so \(Cd\,\tau^{-H}\le\epsilon/16\) and \(nb_0\tau^{-K}/2\le\epsilon/16\), respectively. Thus \(H=O(1+\log(d/\epsilon))\) and \(K=O(1+\log(n/\epsilon))\). Degrees \(p_a>H\) can be discarded in the residual, and \(p_a>K\) in the saddle. Binary exponents are compared before constructing any slot lists. The saddle is computed exactly through \(K\) by ordinary univariate series multiplication in the fixed point recurrence, followed by integration of its derivative. Even repeated multiplication for \(p_a\le K\) costs polynomial time.

## Compressing the residual

Compute the single scalar \(\sum_{h=1}^H[t^h]\Delta\) by (2)–(3), including \(1/h\) at the exterior. Store coefficient gates for \(Y_i,E_i,r_i\) indexed by color, history length \(\ell\) and remaining degree \(h\) with \(\ell+h\le H\). Regard \(r_i\) as a function constant in the history. A reference to a child at \(b+c_k\) passes through a restriction gate \(f\mapsto [b\mapsto f(b+c_k)]\), that is, the parent uses the child evaluated after appending the fixed block. For each product of \(p\) factors at marker degree \(h\), sum over \(h_1+\cdots+h_p=h-p\). There are \(\binom{h-1}{p-1}\le2^H\) choices. Assemble each product using binary product gates. The outer sums may have polynomially many inputs. Each child satisfies the budget on length plus remaining degree and every recursion reduces degree. No count vector is used as a gate index. The circuit size is polynomial in input length and \(2^H\).

Give each gate a nonnegative rational weight \(W_g\), without expanding its terms. Use weight one for the terminal values of \(r,Y\), weight \(\ell\) for the terminal value of \(E\), products of weights for product gates, unchanged weights for restrictions, and sums of weights multiplied by positive scalar magnitudes at sum gates. For a coefficient proportional to \(x_a\) use \(m_a\) in its weight, keeping \(x_a/m_a\) separately. This includes \(1/h\) at the exterior. Omit zero weights, handling an empty root as zero. By (5) the root weight \(W\le Cd\). Normalized by these weights, each gate is a convex sum with complex multipliers of modulus at most one, a binary product, a restriction or a leaf bounded by one. All normalized functions consequently have modulus at most one for every history, including illegal ones.

Use atoms of the form
\[
 \gamma\prod_{\alpha} f_\alpha(b_{i_\alpha}),\qquad
 |\gamma|\le1,\quad 0\le f_\alpha\le1,
\]
where the functions are \(y_i\), or the terminal deficit divided by its positive length, each with a nonnegative integer offset added to the argument. Here \(y_i\) is viewed as a scalar function of \(b_i\). A restriction adds offsets. A product concatenates factors. Sum scalars only change \(\gamma\). Induction gives at most \(h+1\) leaf factors for any atom at a degree-\(h\) message, since \(\sum_j(h_j+1)=h\) at a product. All intermediate products and exterior atoms have at most \(H+1\) factors. This bound persists under compression by selecting existing atoms.

To specify the approximation measures, send one visit from the root at the empty history. At a normalized sum choose a child with its convex weight, excluding the complex multiplier. At a product visit both inputs, counting repeated inputs separately. At a restriction append the fixed block. Let \(\nu_g\) be the expected counting measure of visits to \(g\) by history, \(v_g=\|\nu_g\|_1\), and \(\mu_g=\nu_g/v_g\) for \(v_g>0\). Discard unreachable gates. This definition uses only the original circuit and its rational weights. There is no conditioning on the approximations. The total \(B=\sum_g v_g\) is polynomial. Indeed each unfolded visit tree selects one summand per sum gate. The activity nodes in that tree spend marker degrees totaling at most \(H\), and each occurrence spending \(p\) introduces \(p\) child messages, at most \(p\) restrictions and \(p-1\) binary products. With scalars incorporated in sums this gives \(B=O(1+H)\). It can also be computed by propagating scalar visit weights down the DAG.

Here is the only inner-product oracle needed. For two atoms at gate \(g\), take the union of their labels, of size \(k\le2(H+1)\). Propagate visit weights from the root through the DAG, recording at each node the counts of just these \(k\) labels in the incoming history. At restrictions add the projected block counts. At a product copy the visit weight to both inputs. At a sum multiply it by the appropriate convex weight. The history length is fixed at each node, so histories with the same projected counts give exactly the same transitions. The number of projected count states is at most
\[
 \binom{H+k}{k}\le 2^{3H+2}.
\]
At \(g\) multiply by the atom product with complex conjugation, sum, and divide by \(v_g\). This computes the exact inner product under \(\mu_g\), regardless of correlations among counts. In particular the oracle avoids a factor \(d^H\).

Evaluate gates from leaves to root. A gate fed by compressed lists forms the exact operation on these lists before local compression. For products this means at most \(M^2\) pairs, for sums at most fan-in times \(M\) atoms, and for restrictions at most \(M\). The restriction to **binary products** is essential when degrees vary. Write \(G=\sum_j p_j g_j\) for the resulting probability mixture of atoms. Replace it by an equally weighted average of \(M\) selected atoms, with repetition allowed. At step \(l\) with current selected sum \(U\), choose \(j\) minimizing
\[
 \|U+g_j-lG\|^2_{L^2(\mu_g)} .
\]
Averaging that quantity over \(p_j\) gives at most \(\|U-(l-1)G\|^2+1\), by expansion of the Hermitian square and the unit bound. Thus the output has local \(L^2\) error at most \(M^{-1/2}\) and still has modulus at most one pointwise. This is the complex form of [Yin and Zhang, §2.2, Algorithm 1 and Proposition 4](https://arxiv.org/pdf/2611.41741#page=6). The measures and the counts oracle here are specific to (2)–(3).

The global error follows by integrating **absolute** error. At each sum, inherited error at the current history is at most the convex combination of child errors. At each product it is bounded by the sum of both child errors by telescoping with both exact and stored functions bounded by one. A restriction sends the error to its appended history. Consequently unrolling these inequalities gives root error in normalized units at most
\[
 \sum_g\int |\text{local error}_g|\,d\nu_g
 \le \sum_g v_g/\sqrt M=B/\sqrt M.
\]
The expected counting measures count every path through a shared gate. No independence of errors or histories is used. Choose \(M\ge\max(1,(16WB/\epsilon)^2)\), rounded up. The unnormalized compression error is at most \(\epsilon/16\). Using the weights of the **exact** circuit throughout avoids a dependence of the visit measures on previous compression choices.

## Bit bounds and output

All exact operations use rational real and imaginary parts. In particular no oracle for comparing radicals is required. For the saddle and for weights through degree \(L=\max(H,K)\), a common denominator can be obtained by taking the product of the denominators of input components and \(m_a\), all \(N_i\), and \(L!\), to power \(O(L+1)\). Any expanded term uses \(O(L+1)\) elementary factors, including integer slot counts. Intermediate products use disjoint degree budgets. Expanded trees have \(O(L+1)\) nodes with labels and degree choices of polynomial bit length, so even the logarithm of the number of terms is polynomial. These observations bound both numerators and denominators, including partial sums and products during series convolution. Use reduced rational arithmetic.

Each normalized transition is a ratio of polynomial-bit weights. A path in the DAG uses an arc at most once, so the product of all arc denominators clears every visit probability and every projected-count weight. The bit size of this product is polynomial in the circuit size and the input length. Path sums remain bounded by \(B\). Atom values use at most \(O(H+1)\) rational factors, as each retained atom comes from a single expanded term. A compressed list has denominator \(M\) in its averaging weights at each gate. Prior averaging weights are discarded upon selection. Hence every Gram matrix entry, objective comparison and selected value uses polynomially many bits, even if some \(v_g\) are very small. The bounds on \(H,K,M\) prove the promised bit complexity.

The computed rational log \(L_0\) has absolute error at most \(3\epsilon/16\) and magnitude \(O(n+d+1)\) by (4)–(5). Compute \(e^{L_0}\) with relative error at most \(\epsilon/8\) using range reduction. Choose signed integers \(k,j\) by rounding approximations to \(\Re L_0/\log 2,\ \Im L_0/(2\pi)\) accurate to \(1/4\). This keeps both components of \(L_0-k\log 2-2\pi i j\) bounded. Evaluating the constants to \(O(1+\log(n+1)+\log(1/\epsilon))\) bits with sufficient guard bits controls absolute reduction error. Geometrically convergent series for \(\log 2\) and \(\pi\), followed by the exponential Taylor series on a bounded set and dyadic rounding, suffice in polynomial time. Return the reduced mantissa and exponent \(k\). The total relative error is at most \((1+\epsilon/8)e^{3\epsilon/16}-1<\epsilon\).

## Audit of two alternate steps

* For the original fixed-degree proposal, replacing color \(i\) by \(N_i\) singletons is valid when all independent slot choices are retained, including collisions. At the level of the interaction polynomial put \(z_i=\sum_j z_{ij}\). Extracting \(\prod_j z_{ij}\) gives \(N_i!\) times the old coefficient of \(z_i^{N_i}\). The singleton activity distribution is exactly the multinomial expansion of the substituted interaction. Symmetric singleton saddle coordinates equal the old coordinate by uniqueness of the formal solution, and the action is unchanged. Dropping collided types prematurely changes this saddle. Explicit singleton distributions may take too much time with unbounded degree. The bounded continuation in (2) avoids that issue.
* The suggested determinant argument also works. At any \(1<\rho<\tau\) use the positive saddle \(w(\rho)\) and let \(u=w(\tau)-w(\rho)\). With \(\alpha=(\rho/\tau)^2\) and \(J_\rho\) the derivative of the fixed point map at \(w(\rho)\), monotone convexity gives \(J_\rho u\le\alpha(w(\tau)-1)-(w(\rho)-1)\le\alpha u\). With \(v=u/w(\rho)\) componentwise, the Jacobian identity of [Theorem.md](Theorem.md) implies \(B(\rho)v\le[1-(1-\alpha)w(\rho)]\odot v\le\alpha v\). Restrict first to active labels, where \(v>0\). Inactive rows and columns vanish. Thus the trace series is at most \(-d\log(1-\alpha)/2\). Equation (5) instead gives the bound directly for the syntactic mass used in the algorithm.
