# Independent internal audit of the succinct approximation claim

13 December 2026. Private. I first reconstructed the argument from [Succinct.md](Succinct.md) alone. I then checked the linked dyadic factorial argument. This is a mathematical audit. It does not establish novelty, implementation performance or stability in fixed precision.

**Verdict.** The deterministic relative approximation theorem survives the tests below. The initial draft had a false literal statement about denominators and an ambiguity concerning which coefficients are differentiated. I checked that the revised draft includes both repairs. I found no obstruction from unbounded degrees, repeated colors, sharing gates, zero activity, or exact computation of the visit measures.

## Two repairs

1. In §5 replace “all input denominators” by “all denominators of rational scalar weights in the raw circuit, including the normalization of the activity, the factors \(1/N_j\), and \(1/h\).” For \(N=17,\ x_2=1,\ R=2,\ s=1\), (A) reads \(16\le17\). The degree-two deficit summand has scalar \(x_2/N=1/17\) before scaling the leaf. No power of the input coefficient denominators clears it. The bit proof below uses the corrected statement.
2. The monomial shift as written is for derivatives in \(c_i,w_a\) of the natural input. For normalized parameters \(x_a\) and multiplicities \(k_a\), let \(b=\sum_a k_a a,\ B=N-b\). If \(B\ge0\), then
   \[
     \partial_x^k Z_N(x)=(-1)^{|k|} N^{-b}(N)_b Z_B(x'),\qquad
     x'_a=x_a(B/N)^a .
   \]
   Remove variables with \(B_i=0\) and every interaction touching them. The value is zero if any \(B_i<0\). For \(N=2,\ x_2=1/16\), \(Z=1-x_2/2\) gives \(\partial_{x_2}Z=-1/2\), whereas the unadjusted shift gives \(2\). In either parameter convention, the new incident quantity for \(a_i>0\) is the old one multiplied by \((B/N)^{a-e_i}\le1\). This proves inheritance for the surviving colors.

## Reconstruction and attempted counterexamples

**Subsets and exhausted colors.** Treat copies as distinct in the matching sum. For a prescribed vector \(k\) of edge counts using \(b=\sum k_a a\le N\), the number of matchings is
\[
 \frac{(N)_b}{\prod_a (a!)^{k_a} k_a!}.
\]
Multiplying by \(\prod_a(-x_a t^{p_a}a!/N^a)^{k_a}\) gives the coefficient expansion. Repeated copies of a listed interaction can be treated as labeled parallel types. For a fixed available vertex of color \(i\), the number of incident subsets of type \(a\) after deletions \(b\) is
\((N-b-e_i)_{a-e_i}/(a-e_i)!\) when feasible. Its product with the edge weight is
\[
 -\frac{a_i x_a t^{p_a}}{N_i}
 \frac{(N-b-e_i)_{a-e_i}}{N^{a-e_i}} .
\]
If \(D_b\) is the residual matching sum, its constant coefficient is one. Multiplying the last fraction by \(D_{b+a}/D_{b+e_i}\) yields precisely the ordered product of \(Y_j(c)=g_j(c)D_{c+e_j}/D_c\) at successive histories. Splitting \(D_b/D_{b+e_i}\) by the edge using the vertex proves (B). The corresponding marked edge calculation at zero gives \(-t^{p_a}\Pi_{L(a)}(0)\). When a choice is impossible the first exhausted factor is zero by (B) at every degree, since the right side has the form \(0+O(t^2)Y_i\). Formal recursion extends the functions to all nonnegative histories. In particular subsequent factors are defined even on a path following an exhausted color. There is no history-dependent branch pruning in the compression circuit.

**One deficit.** The coefficient \(r_i-Y_i\) has constant term \(\min(b_i,N_i)/N_i\). Telescope in the indicated word order, retaining exactly one factor \(E_j/N_j\) and only ordinary factors elsewhere. On an expanded root term at degree \(h\) the sum of interaction degrees over the entire term is \(h\). The sum of all prefix lengths on any path is therefore at most \(h\). The sole deficit leaf has unscaled value at most \(h\), which cancels the root divisor \(h\) in the upper bound. This argument includes exhausted colors and relies on expansion *before* taking absolute values of the coefficients.

**Contraction.** At \(\tau\), absolute activities yield a monotone iteration bounded by \(1+s/R\). The formal coefficients stabilize in each degree and monotone convergence gives a finite evaluation \(r\). Write \(D=\operatorname{diag}(r)\). Direct differentiation gives
\[
 J_{ji}=\sum_a a_j a_i |x_a|\tau^{p_a} r^{a-e_i}/N_j,\qquad
 A_{ij}=r_iJ_{ji}/r_j .
\]
The denominator in the deficit recursion is \(N_j\), even for a child of the original color. With \(u=q'\mathbf1-r\), convexity along that positive direction gives \(Ju\le \lambda u\) for \(\lambda=s/(Rs')<1\). Hence \(v=D^{-1}u\) satisfies \(v^\top A\le\lambda v^\top\) and \(\kappa=\max v_i/\min v_i\le q's'/(s'-s/R)\). Replacing the unique deficit leaf by one and ordinary leaves by one, the depth-\(l\) chain of deficit transitions including the root has mass \(\mathbf1^\top A^l\mathbf1\) for \(l\ge1\). Ordinary subtrees sum to the majorant \(r\) independently of their offsets. The root identity uses \(\sum_i a_i=p_a\). Thus the absolute coefficient norm of \(G\) at \(\tau\) is at most \(\kappa d\lambda/(1-\lambda)\). This avoids assuming the finiteness of a deficit solution in advance. The stationary derivative of \(S\) bounds its norm by \(\sum_i N_i(r_i-1)/2\le s'n/2\). Exponentiating the formal identity now gives \(Z=\exp(S+G)\) on \(|t|<\tau\). The log here is its branch from \(t=0\).

**Binary degrees.** Test \(p_a\) against \(H,K\) by adding the binary exponents. Build words only for \(p_a\le H\). Form the transformed activities only for retained degrees. Their bit lengths are polynomial since they use at most \(\max(H,K)\) factors of the input rationals or their reciprocals. This reasoning applies to shifted inputs even when the shift vector itself has exponentially large coordinates. Compute \(b\) by binary integer products first. In particular an omitted high-degree term can still be the parameter being differentiated. The shift must precede omission. The extensive series uses triangular convolution through \(K\), with a common denominator dividing \(K!(\prod_i N_i\prod_a D_a)^K\) for common Gaussian rational denominators \(D_a\) of the retained \(x_a\). The absolute majorant controls all partial products of at most \(K\) factors by \((q')^K\) before external scalar multipliers. There is no \(2^K\) enumeration. One may hard-code rational \(1<\tau_0<\tau\) and rational upper estimates for the two norm constants.

## Compression and bit bounds

**Circuit conventions.** Distinguish \(r_i,Y_i,E_i\) in a shared gate key together with the degree and history length. Give the intermediate products of each specific ordered summand their own gates. Attach rational scalar weights and phases to sum wires, inserting a sum if necessary. Split each complex activity once per use. Remove zero weights, zero mass nodes and unreachable nodes. At coefficient degree \(h\), an interaction of degree \(p\le h\) needs \(\binom{h-1}{p-1}\) weak compositions, and at most \(p\) deficit positions per composition. Binary products give polynomial circuit size \(P\), counting wires, since \(2^H\) is polynomial in \(d/\epsilon\). Count constant-one leaves as well. Each expanded term at degree \(h\) has at most \(h+1\) leaves by induction from \(\sum h_i=h-p\). Any partial product obeys the same upper bound, and any expansion at a shared descendant is still an admissible summand at every history reaching that gate. Thus the number of visits in a realized expansion is at most \(T=(H+1)(P+1)\), by covering it with root-to-leaf paths. In particular \(V\le T\), even for a shared gate used by both children of a product.

**Mass.** Take the degree-zero deficit leaf to be \(\min(b_i,N_i)/H\) and carry \(H\) in its scalar mass. This leaf is bounded wherever evaluated, including every offset obtained by concatenating any pair of retained child summands. All offsets arise from original paths, with total length at most \(H\). No numerical evaluation of \(N_i(r_i-Y_i)\) occurs. Replacing each activity by \(|\Re x_a|+|\Im x_a|\) inflates a term by at most \(2^{H/2}\). Scaling the sole deficit by \(H\) and using \(1/h\le1\) gives \(W\le H2^{H/2}Cd\). A zero mass root returns the exact zero correction through degree \(H\).

**Exact visits.** For a sum edge \(e:v\to u\) set \(\alpha_e\) to its normalized probability, and set \(\alpha_e=1\) for each product edge. Count edges separately even when endpoints agree. For every coordinate set \(I\) the projected measures satisfy
\[
 \mu_u^I=\sum_{e:v\to u}\alpha_e\,(\mathrm{shift}_{c_e|I})_*\mu_v^I,
 \qquad \mu_{\rm root}^I=\delta_0.
\]
Projection commutes with all fixed shifts. Weights are independent of the history at a gate. The support size is at most \(\binom{H+|I|}{H}\). For an atom pair \(|I|\le2H+2\), giving \(2^{O(H)}\) states. Computing this recurrence separately for each pair gives its exact Gram entry after division by \(m_u\). It would be incorrect to normalize by a probability of *ever* visiting \(u\).

Writing \(\eta_v\) for the local absolute compression error and \(\Delta_v\) for the absolute error relative to the original normalized gate, boundedness gives
\[
 \Delta_v(b)\le\eta_v(b)+\sum_{e:v\to u}\alpha_e\Delta_u(b+c_e).
\]
Integrating against the full measures and summing over gates cancels every nonroot child term **with multiplicity**. The greedy averaging argument in §4 gives \(\|\eta_v\|_{L^2(\mu_v/m_v)}\le M^{-1/2}\), so \(\Delta_{\rm root}(0)\le V/\sqrt M\). This uses the original measures throughout. Multiplying by \(W\) gives the stated error.

**A witness for the visit calculation.** Take \(N=(1,1,2)\), \(x=1/64\) on each of \((1,0,2),(1,1,1),(2,0,1)\), with \(R=2,s=1\) and sorted words. Condition (A) holds with equality on the first color. The last type is impossible and at most one edge fits. Directly \(Z=1-3xt^3/2\), \(S_3=-3x\), \(G_3=3x/2\). For the isolated degree-three circuit, mass is \(Hx(2+5/2+5/2)=7Hx\). The common degree-zero \(E_3\) gate at length two receives visits of weight \(1/14\) each at histories \((1,0,1),(1,1,0),(2,0,0)\). Its mass of visits is \(3/14\) and normalized squared leaf norm \(1/(3H^2)\). The first history contributes \(x/2\). The \(E_1\) gate at length one contributes \(x\) from the impossible interaction. Both are required to recover \(G_3\).

**Rational sizes.** Let \(D_0\) be the product of denominators of all raw scalar weights. Each expanded term has denominator dividing \(D_0^T\) and magnitude at most \((1+\max_e|\mathrm{weight}_e|)^T\). The number of terms is at most \((P+1)^{T+1}\). These bounds apply at every subgate and yield polynomial bits for all raw masses and all normalized probabilities. Let \(D_1\) be the product of all normalized probability denominators. Every directed path uses each edge at most once, so \(D_1\) clears all projected measures. Each entry is at most \(T\). Thus nonzero \(m_v\) and \(1/m_v\) have polynomial bit length. A factor \((H\prod_i N_i)^{2H+2}\) clears the additional denominators of atom pair products. Greedy objectives use polynomially many Gram entries with rational coefficients from probabilities, list lengths and step counts. Reduced exact arithmetic has polynomial bit cost. Each retained list may be padded to exactly \(M\) by generating \(M\) choices with replacement. Sum and binary product candidate counts are at most \(PM\) and \(M^2\). Nothing requires computing the full joint history distribution.

## Explicit output budget

For a shifted result also approximate \(L=\log (N)_b\) with error \(\epsilon/64\). Over the integer intervals \(B_i<j\le N_i\) group \(2^{k-1}\le j<2^k\) and use
\[
 \log j=k\log2-\sum_{r=1}^p(1-j/2^k)^r/r + \rho,\qquad |\rho|\le2^{-p}.
\]
Use the corresponding positive series at \(1/2\) for \(\log2\). With \(k_{\max}=1+\lfloor\log_2 n\rfloor\), choose \(n(k_{\max}+1)2^{-p}\le\epsilon/64\). The power sums on each interval follow from telescoping \((u+1)^{r+1}-u^{r+1}\) in increasing \(r\), with polynomial bits. Use \(L=0\) for an unshifted value.

The resulting rational log \(w\) has error at most \(4\epsilon/64\) and size \(O(n(1+\log n))\). Choose \(Q=2^\ell\ge\max(1,|w|)\) with \(\ell=O(1+\log n)\). Put \(\delta=\epsilon/[128(3Q+4n+1)]\). Approximate \(\exp(w/Q)\) by an exact rational Taylor polynomial of degree \(m\) with \(9/(m+1)!\le\delta\). The relative tail is at most \(\delta\) since the modulus of the exact exponential is at least \(1/e\). Round the initial value and each of the \(\ell\) squarings to relative error at most \(\delta\) using one shared binary exponent for the two components. Compute each mantissa product exactly before rounding. The Taylor error, initial rounding and subsequent squarings have total multiplicity at most \(3Q\). Scaled binary powering and multiplication of any remaining \(c^B\) or \(N^{-b}\) factors require at most \(4n+1\) further error multiplicities by unfolding their product trees, including input roundings. The overall relative error is at most
\[
 \exp(4\epsilon/64+\epsilon/128)-1<\epsilon .
\]
Mantissas need \(O(1+\log(1/\delta))\) bits. Signed exponents have polynomial bit length because their magnitudes grow at most proportionally to \(Q+n\) times polynomial input bit bounds. The falling-factorial estimate also covers \(B=0\), where the reduced coefficient is one.
