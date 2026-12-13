# A sharp cubic error bound for signed quadratic activities

Private independent internal review, 13 December 2026. The proposed uniform bound survives. Sharpness here means the best leading constant at each fixed row load, approached by flat examples. At fixed entry moduli, the worst phases can also be identified exactly. The one genuinely four-index diagram admits a cubic-time upper bound with a refinable error. These are analytic and arithmetic statements. No claim about roundoff, speed on unseen tests or priority follows.

## Statement

Let \(D=\operatorname{diag}(N)\), \(n=\sum_iN_i\), \(W_{ij}=-Q_{ij}/(c_i c_j)\), \(A=|W|\) entrywise, \(\alpha=\max_i(AN)_i<1/4\), \(\beta=\max A_{ij}\). Here \(Q\) is complex symmetric, \(c_i>0\), \(N_i\) are positive integers. Use \(q=1+s\), \(s=\alpha q^2<1\), \(z=1-s\). Set
\[
 T_b=\partial^N\{x^b\exp(c^\top x+x^\top Qx/2)\}(0),\quad
 Z=T_0/c^N,\qquad M_b=(T_b/T_0)/(N/c)^b .
\]
Define the origin branch \(1/r=1-WDr\), \(R=\operatorname{diag}r\), \(C=RWR\),
\[
 H=D-DCD,\quad K=H^{-1}-D^{-1}=C(I-DC)^{-1},\quad
 S=\sum_i N_i((r_i-1)/2-\log r_i),\quad L_1=-\tfrac12\log\det(I-CD).
\]
Every log follows its branch from \(W=0\). With sums over all ordered indices, put
\[
 L_2=\tfrac34\sum_iN_i K_{ii}^2+
 \sum_{ij}N_iN_j\big(\tfrac12 K_{ii}K_{ij}K_{jj}+\tfrac13 K_{ij}^3\big).
\]
Then
\[
 |\log Z-S-L_1+L_2|\le L_3(A)
 \le\boxed{\frac{5n\beta^3 q^7}{2z^6}}.                                      \tag{1}
\]
The notation \(L_j(A)\) substitutes \(W=A\) throughout, including a fresh positive saddle.

Use inverse scaling \(u=1/k\) with \(N\mapsto kN, Q\mapsto Q/k\), including \(kN\) in the marker normalization. The symbol \(M_b^{[2]}\) keeps powers through \(u^2\) coefficientwise in the activities, then sets \(u=1\). Define
\[
 f_0=q,\quad f_1=q^3/z^2,\quad f_2=q^5(3+2s)/z^5,\quad
 f_3=5q^7(3+7s+2s^2)/z^8,
\qquad h_0=q^2,\quad h_j=(f_j-h_{j-1})/\alpha .
\]
At \(\alpha=0\) take limits. For small \(\alpha\), the following polynomials avoid the division.
\[
 h_1=q^4(3-s)/z^2,\quad h_2=q^6(15-10s+6s^2-s^3)/z^5,\qquad
 h_3=q^8(105-36s+74s^2-31s^3+9s^4-s^5)/z^8.
\]
Writing \(\delta=\mathbf1_{i=j}/N_i\), the errors obey
\[
 |M_{e_i}-M_{e_i}^{[2]}|\le \beta^3 f_3,\qquad
 |M_{e_i+e_j}-M_{e_i+e_j}^{[2]}|
 \le (1-\delta)\beta^3 h_3+\delta\beta^2 h_2.                             \tag{2}
\]
There is a useful algorithmic choice. Keep the falling factor \((1-\delta)\) exact, truncating only the two deletion ratios' product. This removes the entire \(\delta\beta^2h_2\) term. The result for a repeated marker with \(N_i=1\) is then identically zero. A physical deletion ratio has modulus at least \(1/(1+\alpha q)\), by the same recursion used below. Thus each admissible marker has modulus at least \((1-\delta)/(1+\alpha q)^{|b|}\), taking \(\delta=0\) for a singleton. These bounds can also certify relative marker errors.

## Fixed-order signs and analytic validity

The proof of the finite-remainder property is included to specify precisely what use of [the general theorem](Theorem.md) is needed. The matching model has \(kN_i\) vertices of type \(i\), with each unordered pair of distinct vertices of types \(i,j\) carrying weight \(-uW_{ij}\). Splitting at a remaining vertex after removing counts \(g\) gives the deletion ratio
\[
 P_i(g)=\Big(1-\sum_j W_{ij}(N_j-u(g_j+\mathbf1_{i=j}))P_j(g+e_i)\Big)^{-1}.
                                                                            \tag{3}
\]
The singleton marker equals \(P_i(0)\), and the pair equals \((1-u\delta)F_{ij}\), \(F_{ij}=P_i(0)P_j(e_i)\). These are formal polynomials in \(u\) at each activity degree, even at impossible histories. The first illegal choice has a zero multiplier. In particular the answer vanishes when a repeated marker exceeds the size of its class.

Geometric expansion gives ordered trees whose unmarked weights are nonnegative monomials times products \(\prod(1-u a_l)\), \(a_l\ge0\). Order ancestors first. At a physical \(u\), all prefix products lie in \([0,1]\) because the first illegal choice has multiplier zero. Expanding from the right and stopping at the first \(p\) selected terms gives the sign \((-1)^p\) and absolute remainder at most \(u^p e_p(a)\) after truncation at \(p-1\). This argument holds for the bare two-root product at \(u=1\) when the pair is admissible. For \(\delta=1\) only its formal coefficients are needed. Radial scaling \(W\mapsto tW\) gives
\[
 2t\partial_t \log Z(k)=k\sum_i N_i(1-P_i(0)).
\]
Indeed every matched edge covers two vertices. Integration gives the same sign control for
\(\log Z(k)=kS+\sum_{p\ge1}(-u)^{p-1}L_p\), with \(S\) obtained by setting \(u=0\) in (3). In particular the error in (1) has nonnegative activity coefficients.

All formal identities above extend to the required point. At the moduli the unmarked recursion is bounded by \(q\), and it remains bounded after a small radial enlargement since \(\alpha<1/4\). At activity degree \(m\), a fixed number \(p\) of selections costs at most a polynomial in \(m\) since there are at most \(m+2\) choices of factors per selection and each loss is at most \(m+2\). The enlargement absorbs these powers. Absolute convergence, and exponentiation of the formal log, give analyticity and nonvanishing. No infinite expansion in inverse scale needs to converge.

## Positive connected formula and proof of (1)

The following formal Gaussian shift is related to the tilt recorded in [BlowupPrior.md](BlowupPrior.md). Write \(v=k^{-1/2}\) and let expectation denote Wick pairing with the indicated symmetric covariance. The matching expansion gives \(Z(k)=\mathbb E_{-W/k}\prod_i(1+X_i)^{kN_i}\). Tilt by \(a=kDr\), so the shift is \(h=-WDr=1/r-1\). The identity
\[
 \mathbb E_{\Sigma} F(X)=
 e^{-a^\top\Sigma a/2}\mathbb E_{\Sigma}[e^{-a^\top X} F(X+\Sigma a)]
\]
follows by testing exponentials. Factoring \(1/r_i\) leaves \(Y_i=\sqrt{k}\,r_i X_i\) of covariance \(-C\), and the constant is \(e^{kS}\). The tilt cancels the linear term. Absorb \(-Y^\top DY/2\) into the Gaussian to obtain
\[
 \log Z(k)=kS+L_1+
 \log\mathbb E_{-K}\exp\left(\sum_{m\ge3}\frac{(-1)^{m-1}v^{m-2}}m
                                  \sum_iN_iY_i^m\right).                     \tag{4}
\]
Quadratic absorption follows by testing a linear exponential and completing the square for small positive definite covariance, then comparing Taylor coefficients. At each activity degree only finitely many pairings contribute since \(K=O(W)\). Thus singular, indefinite and complex inputs entail no assertion about a convergent Gaussian integral.

Taking the log retains connected pairings by unique decomposition into connected components. With \(V\) vertices of degrees \(m_a\ge3\), \(E\) edges and \(p=E-V+1\ge2\), the sign is \((-1)^{2E-V+E}=(-1)^{p-1}\). For an ordered list of degrees the unsigned weight per pairing is
\[
 \frac1{V!\prod_a m_a}\sum_{i_1,\ldots,i_V}
 \prod_a N_{i_a}\prod_{ab\text{ edge}} K_{i_a i_b}.                         \tag{5}
\]
Loops and repeated edges count with multiplicity. This gives \(L_p\) directly. It also determines \(L_2\) above.

At \(W=A\), \(0\le K_{ij}\le\kappa=\beta q^2/z\) and \(KN\le\lambda\mathbf1\), \(\lambda=s/z\), by the Neumann series for \(K\). Choose a spanning tree, bound the other \(p\) edges by \(\kappa\), and sum tree leaves inward. The color sum in (5) is at most \(n\kappa^p\lambda^{V-1}\). For \(p=3\) the connected counts are as follows. The denominator for a sorted list is \(\prod_a m_a\) times the factorials of equal-degree multiplicities.

| Degrees | Connected pairings | Weight |
|---|---:|---:|
| 6 | 15 | 5/2 |
| 5,3 | 105 | 7 |
| 4,4 | 96 | 3 |
| 4,3,3 | 900 | 25/2 |
| 3,3,3,3 | 9720 | 5 |

The disconnected counts subtracted from the full odd double factorials are respectively \(0,0,9,45,675\). For example, four cubic vertices split only into two pairs, in three ways with \(15^2\) pairings each. Hence
\[
 L_3(A)\le n\kappa^3(5/2+10\lambda+25\lambda^2/2+5\lambda^3)
           =5n\beta^3 q^7/(2z^6).
\]
The same spanning-tree argument works at every fixed order. The bounds are equalities on the omitted coefficients for the flat matrix \(W_{ij}=\beta=\alpha/n\).

## Proof of (2) and sharpness

Write \(P_i(0)=\sum_p(-u)^p P_{i,p}\), \(F_{ij}=\sum_p(-u)^p F_{ij,p}\). Each selected child in (3) sums over the ancestors already on its path, including the current parent. Its total weight is at most \(\beta\) times the number of these ancestors. Each unselected child costs at most \(\alpha\). These bounds hold conditionally on all earlier labels. The two-root product starts the second tree with one ancestor. Thus, activity degree by activity degree, the coefficients are bounded by the scalar recursion
\[
 U_l=1+(\alpha+(l+1)y)U_l U_{l+1},\qquad
 f_p=[y^p]U_0,\quad h_p=[y^p]U_0U_1.
\]
The bounds are \(\beta^p f_p\) and \(\beta^p h_p\), respectively. All inequalities are simultaneous equalities in the flat case at the level of coefficients. In particular \(f_p=\alpha h_p+h_{p-1}\) for \(p\ge1\).

One short way to compute the scalar coefficients is to use the flat case of (5). There \(L_p=n\beta^p g_p(\alpha)\), with
\[
 g_1=-\log z/(2\alpha),\qquad
 g_2=q^4(9+s)/(12z^3),\qquad g_3=5q^7/(2z^6).
\]
Radial differentiation yields \(f_p=2(p g_p+\alpha g_p')\), giving the polynomials displayed above since \(d\alpha/ds=z/q^3\). As a separate check, \(U_0=F(\alpha,y)\) obeys
\[
 1-F+\alpha F^2+y(F+2\alpha F_\alpha+2y F_y)=0.
\]
Indeed \(U_l=F(\alpha+ly,y)\). For \(m\) identical vertices and edge weight \(-t\), \(B_m(c)=\partial_x^m e^{cx-tx^2/2}|_{x=0}\) satisfies \(tB_m''-cB_m'+m B_m=0\), and \(B_m'/(mB_m)=c^{-1}F(mt/c^2,-t/c^2)\). Coefficient comparison in \(t\) for every positive integer \(m\) proves the bivariate identity.

At \(u=1\) the second-order truncation of the pair equals
\((1-\delta)(F_{ij,0}-F_{ij,1}+F_{ij,2})+\delta F_{ij,2}\).
Applying the signed bound to the first factor gives (2), including \(\delta=1\). At fixed \(0<\alpha<1/4\) and flat \(W\), the next signed bound, applied one order higher, differs from each leading bound by at most \(O_\alpha(n\beta^4)\) for the log and \(O_\alpha((1-\delta)\beta^4)\) for pairs. The singleton difference is \(O_\alpha(\beta^4)\). This proves sharpness as \(n\to\infty\), without treating the infinite expansion as convergent. In particular \(\beta^2/N_i\) cannot be absorbed uniformly by \(O(\beta^3)\) for the total degree-two truncation when the repeated class stays small.

## Exact local bounds and a cubic-time refinement

**Worst phases.** At fixed moduli the true absolute error is largest simultaneously at \(W=A\), by the coefficientwise signs of the actual remainders. This is an exact characterization, though computing the physical ratios or log at \(W=A\) may be expensive. A useful upper bound is the next omitted coefficient at \(A\).

Use independent activities \(x_{ij}=W_{ij}N_iN_j\) for \(i<j\) and \(x_{ii}=W_{ii}N_i^2/2\), with \(a=e_i+e_j\) and \(x_a=x_{ij}\). At \(p\ge1\),
\[
 F_{ij,p}=\partial_{x_a}L_p-\delta F_{ij,p-1},\qquad F_{ij,0}=r_ir_j,\qquad
 P_{i,p}=N_i^{-1}\sum_a a_i x_a\partial_{x_a}L_p.                          \tag{6}
\]
These follow by activity differentiation of \(\log Z(k)\) and by differentiating the linear coefficients while holding \(Q\) fixed. Thus one gradient of \(L_3(A)\) controls all local markers. In (2), replace \(\beta^3 f_3\) by \(P_{i,3}(A)\) and \(\beta^p h_p\) by \(F_{ij,p}(A)\). With an upper bound on \(\partial L_3\), subtract the **exact** \(\delta F_{ij,2}(A)\) when using (6). The derivatives of \(L_1,L_2\) give all approximants in cubic arithmetic time and quadratic storage after solving for the saddle.

**Cost.** The [enumeration](diffuse_graphs.log) lists every multigraph weight. At \(p=3\) a diagram has at most four color variables. Except for the simple complete graph on four vertices, one can always sum out a vertex with at most two distinct other neighbors, leaving at most three variables. This takes \(O(d^3)\) operations. The exceptional term is
\[
 \tfrac23\sum_{ij}N_iN_j K_{ij} T_{ij},\qquad
 T_{ij}=v^\top K v,\qquad v_k=N_k K_{ik}K_{jk}.                               \tag{7}
\]
Its coefficient is \((3!)^4/(4!3^4)=2/3\). Direct summation takes \(O(d^4)\), or \(d\) dense matrix products and lower-order work by fixing \(i\) and summing a weighted triangle. Explicitly, with \(D_i=\operatorname{diag}(N_k K_{ik})\), \(T_{ij}=(K D_i K D_i K)_{jj}\). The symmetric matrix derivative of (7) under the Frobenius pairing is \(4N_iN_j T_{ij}\), by symmetry of its six edges. These formulas give the exact local next coefficients.

**A simple cubic-time bound with a guaranteed factor.** Work at \(W=A\). Denote entrywise squares by \(K^{\circ2}\). Then
\[
 T_{ij}\le U_{ij},\qquad U=K^{\circ2} D K D K^{\circ2}.
\]
In (7), apply \(2ab\le a^2+b^2\) with \(a=K_{ik}K_{jl}\), \(b=K_{il}K_{jk}\), then interchange \(k,l\) in the second sum. The omitted difference is exactly the weighted sum of \((a-b)^2/2\). In particular this is equality for rank-one \(K\). Define
\[
 B_* = \sum_{ij}N_iN_j K_{ij} U_{ij}.
\]
This is the connected diagram with two opposite edges doubled and the other two edges single, on a four-cycle. It is **already a summand** of \(L_3\) with coefficient one. Indeed the three choices of doubled matching, two choices of its joining singles, and \((3!)^4/(2!2!)\) pairings per choice give weight one after division by \(4!3^4\). Thus replacing (7) by \(2 B_*/3\) produces a local upper bound at most \(5/3\) times \(L_3(A)\).

For the derivative replace \(4N_iN_j T_{ij}\) by \(4N_iN_j U_{ij}\) in the matrix of derivatives with respect to \(K\). The derivative of \(B_*\) contains \(2N_iN_j U_{ij}\) just from its two single edges. Hence the excess matrix is bounded entrywise by twice the derivative of \(B_*\). Pulling back along the entrywise nonnegative activity derivatives of \(K\) gives an upper bound within a factor of three on every \(\partial_{x_a}L_3\) and \(P_{i,3}\).

**Why the same factor survives the diagonal subtraction.** For a repeated marker the bare product has the following formal expression, with \(\mathcal V\) the exponent inside the expectation in (4).
\[
 F_{ii}=r_i^2\,
 \frac{\mathbb E_{-K}[(1+vY_i)^{-2}e^{\mathcal V}]}{\mathbb E_{-K}e^{\mathcal V}}.
\]
In the original Wick product lower the exponent of \(1+X_i\) by two, using the unchanged tilt. This proves the identity for large \(k\) and thus at every activity degree by polynomial comparison. Dividing by the denominator removes components disconnected from the root, the distinguished factor \((1+vY_i)^{-2}\). Its degree \(l\) has unsigned weight \(l+1\). For \(F_{ii,2}\) the root has positive degree because an isolated degree-zero root would leave only the constant after division.

In \(\partial_{x_{ii}}L_3\), mark a loop at a vertex of degree \(l+2\) and differentiate using only the direct term \(dK=dC+\cdots\), \(dC=R(dW)R+\cdots\). The loop fixes its vertex color to \(i\). Removing it leaves a connected diagram with a distinguished degree-\(l\) root, exactly as above. The choice of vertex converts \(1/V!\) in (5) to the factorial for the remaining unmarked vertices. The remaining weight at this root is
\[
 \frac{2r_i^2}{N_i^2}\frac{N_i}{l+2}\binom{l+2}{2}
       =\frac{r_i^2}{N_i}(l+1).
\]
This operation is reversible by adding a loop with its two chosen leg positions. Thus the direct loop terms alone sum to \(\delta F_{ii,2}\). Every other contribution is nonnegative. In particular \(B_*\) has no loops even when multiple vertices are assigned equal colors. Its activity derivative remains in \(F_{ii,3}\) after subtraction. The excess bound by \(2\partial B_*\) therefore also gives a factor of three for the bare repeated-marker coefficient and the sharpened total error in (2).

**Optional refinement in cubic time.** Put \(m_k=\max_l K_{kl}\). For any fixed positive vector \(g\), set \(D_g=\operatorname{diag}((Kg)_k/g_k)\), \(B=D_g-K\). For each \(i,j\) and any bounded-size index set \(J\), for example \(\{i,j\}\),
\[
 T_{ij}\le\min\left\{\left(\sum_k v_k\sqrt{m_k}\right)^2,\quad
 v^\top D_g v-(Bv)_J^\top B_{JJ}^{+}(Bv)_J\right\}.                         \tag{8}
\]
The first follows from \(K_{kl}\le\sqrt{m_km_l}\). The second uses
\(w^\top B w=\sum_{kl}K_{kl} g_k g_l(w_k/g_k-w_l/g_l)^2/2\ge0\).
Minimizing \((v-u)^\top B(v-u)\) over \(u\) supported on \(J\) proves the formula, including a singular principal block by the pseudoinverse. Equivalently any such \(u\) supplies the valid subtraction \(2u^\top Bv-u^\top Bu\). This avoids numerical rank decisions when certifying. Taking \(g=N\) gives equality for the flat model. Enlarging \(J\) decreases the second upper bound monotonically to the exact contraction. For \(d\le3\), take at least \(d-1\) distinct indices for equality since \(Bg=0\). Both bounds together require only \(O(d)\) operations per pair for fixed \(|J|\).

Take the entrywise minimum with \(U\), preserving both factor guarantees. Use the symmetric upper estimates for \(T_{ij}\) separately in the **value** and **edge derivative** of (7). Do not differentiate the upper estimate itself. Pull the resulting gradient back through the saddle exactly. This preserves the order because every derivative of \(K\) with respect to an activity is nonnegative at \(A\) by its positive series. Explicitly,
\[
 (I-R^2 W D)\,dr=R^2(dW) D r,\qquad
 dK=(I+KD)\,d(RWR)\,(I+DK).
\]
The transposed linear solve and matrix products cost \(O(d^3)\) for all components together. All the other diagrams can be differentiated by reversing their contractions with constant arithmetic overhead. Streaming the cubic sums, accumulating only scalar, vector and matrix adjoints, suffices for \(O(d^2)\) storage. This yields simultaneous cubic-time local upper bounds for (1) and (2), exact on the flat omitted coefficients. Take the smaller of these and the uniform bounds. The same procedure can use component-specific row loads on disconnected input.

**Larger local domain.** The local arguments only require a finite positive saddle \(r\ge1\) at \(A\) with \(\rho(R^2 A D)<1\). This criterion agrees with \(\rho(CD)<1\) by diagonal similarity. The implicit function theorem continues it slightly beyond \(A\) along the positive ray, with positive denominators. Monotone iteration from one is bounded by this continued solution and supplies the needed absolute convergence. The stable positive solution equals the minimal one, since the difference from a smaller solution is nonnegative and dominated by its product with \(R^2 A D\), whose spectral radius is below one. Thus (1) through its local first inequality, (6) and (8) survive outside the scalar row condition. In the marker lower bound one may replace \(1/(1+\alpha q)\) by \(r_i/(2r_i-1)\) for each root, using the positive comparison saddle.

## Checks

[The rational and flat tests](diffuse_crit_check.py) compare (2) with exact deletion on small weighted examples and check the limiting constants with a high-precision one-variable recurrence. [The output](diffuse_crit_check.log) shows all four ratios to the bounds approaching one. The small cases also test a separate upper bound obtained by retaining one ancestor label and majorizing the rest of the history by its length. The graph weights were computed independently by [enumerating connected pairings](diffuse_graphs.py). [Exact rational diagram gradients](diffuse_local_check.py) agree with the deletion coefficients for 52 ordered pairs, including absent activities and repeated indices. The refinement (8) used two distinct retained indices. The maximum excess over the bare pair coefficient on the four-color example was below 0.3 percent. The proofs above do not require numerical extrapolation.
