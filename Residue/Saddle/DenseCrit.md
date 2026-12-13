# Dense activities with binary multiplicities

Private independent internal check, 13 December 2026. I found no counterexample. The extra row bound must account for the dependence of each deletion history on the word being summed. The following proof handles that dependence. It computes the correction directly in the deletion recursion, so it needs neither the Gaussian formula (8) nor the second margin in (4) of [Theorem.md](Theorem.md).

## Claim and scope

Fix \(D\ge2,\ C>0,\ R>1,\ 0<s\le1,\ q=1+s\). For binary positive integers \(N_1,\ldots,N_d\) put \(n=\sum_i N_i\). The input explicitly gives these integers, a rational tolerance \(0<\epsilon<1\) and the nonzero Gaussian rationals \(x_a\), indexed by vectors of degree \(2\le |a|\le D\). Assume
\[
  |x_a|\le\frac{C N^a}{a!\,n^{|a|-1}},
  \qquad \frac R{N_i}\sum_a a_i |x_a|q^{|a|}\le s\quad(1\le i\le d).
\]
There is a deterministic algorithm returning a complex dyadic mantissa and signed binary exponent approximating
\[
 Z_N(x)=N![z^N]\exp\left(\sum_i z_i-\sum_a x_a(z/N)^a\right)
\]
with modulus of relative error at most \(0<\epsilon<1\) in time polynomial in input length and \(1/\epsilon\). The promise is sufficient, with no requirement to decide exact inequalities involving sums of radicals. All constants below can be fixed as rational bounds using the strict slack \(R>1\). Complex relative error is measured against \(|Z_N|\) as a whole. Ordinary unscaled fixed-point output can need exponentially many bits in the binary orders.

## Direct recursion

Give each of \(N_i\) labeled vertices color \(i\). An edge of composition \(a\) has weight \(-z x_a a!/N^a\), where \(z\) now denotes a scalar activity marker. Summing over matchings gives \(Z_N(zx)\) by distributing labeled vertices among edges. A vertex deletion ratio is the remaining partition function after deleting that vertex divided by the partition function before deletion. The following formal polynomial algorithm encodes the ratios, with \(u\) tracking finite-population effects and \(w=u b\) for an incoming vector \(b\) of previous deletions.

For a fixed word \(j_1,\ldots,j_m\) with counts \(a-e_i\) put \(c_\ell=e_i+\sum_{r<\ell} e_{j_r}\) and set
\[
  T_j(c;w)=\left(1-\frac{w_j+u c_j}{N_j}\right)
              P_j(z,u,w+u c),\qquad
  P_i(z,u,w)=1+zP_i(z,u,w)\sum_{a:a_i>0}
       \frac{a_i x_a}{N_i}\prod_{\ell=1}^{m}T_{j_\ell}(c_\ell;w).
\]
The factor \(z\) determines every coefficient from lower activity degrees. For a marked edge \(a\) use the word of counts \(a\) and \(c_\ell=\sum_{r<\ell} e_{j_r}\), with no initial root. Define
\[
 M_a(z,u)=\prod_{\ell=1}^{|a|}T_{j_\ell}(c_\ell;0),\qquad
 F_h(u)=\frac1h[z^{h-1}]\sum_a x_a M_a(z,u)
       =\sum_{j\ge0}(-u)^j A_{h,j}(x).
\]
At \(u=1,w=b\) the first recursion splits on the incident edge at a specified available vertex. The remaining choices contribute the displayed linear factors, and deleting the vertices in sequence telescopes the ratios. Every impossible selection first encounters a zero choice factor. The formal continuation beyond that zero contributes nothing. Differentiating with respect to the activity marker distinguishes one edge and gives
\[
                   \log Z_N(zx)=-\sum_{h\ge1}z^h F_h(1).
\]
This is initially a formal identity. Each activity monomial contributing to \(F_h\) has a nonnegative scalar weight times \(\prod_\ell(1-u f_\ell)\) for nonnegative numbers \(f_\ell\) of the form previous deletions of the current color divided by its population. Hence \(A_{h,j}\) have nonnegative coefficients.

Order these factors with all ancestors and earlier choices preceding dependent choices. Before any \(f_\ell>1\), a factor with \(f=1\) has occurred on the same history. Every prefix product at \(u=1\) therefore belongs to \([0,1]\). Expanding from the right until selecting \(p+1\) factors expresses the unsigned remainder as a sum over \(i_1<\cdots<i_{p+1}\) of \(f_{i_1}\cdots f_{i_{p+1}}\prod_{\ell<i_1}(1-f_\ell)\). In particular
\[
 |F_h(1)|\le A_{h,0}(|x|),\qquad
 \left|F_h(1)-\sum_{j=0}^p(-1)^j A_{h,j}(x)\right|
 \le A_{h,p+1}(|x|).                                                \tag{1}
\]

## Bound uniform in dimension and the smallest population

Fix a rational \(\rho>1\) with \(\sigma=\rho^2<R\). Choose rational \(\delta>0\) small enough that
\[
 \sigma C\sum_{m=1}^{D-1}\frac{q^m}{m!}((1+\delta)^m-1)
 \le(1-\sigma/R)s/q .
\]
For a chosen activity degree \(h\) put \(t=\delta n/(Dh)\) and evaluate the positive recursion at \(x\mapsto |x|,\ z=\sigma,\ u=-t,\ w=-tb\). Only paths through a marked edge and at most \(h-1\) subsequent edges are needed. Truncate the tree by depth, replacing deeper ratios by \(1\). This preserves the sought coefficient, since every extra edge costs one factor \(z\). In each actual row of the tree \(|b|+m\le Dh\).

Bounding each previous color count separately would introduce a factor depending on dimension. Put \(r=a-e_i,\ m=|r|\). The increment of the row sum from the new factors, with every child bounded by \(q\), is bounded for this \(m\) by
\[
 \frac{\sigma Cq^m}{m!}
  \left\{\prod_{\ell=1}^m \left(1+t\frac{|b|+\ell}{n}\right)-1\right\}
 \le\frac{\sigma Cq^m}{m!}((1+\delta)^m-1).                         \tag{2}
\]
Indeed \(a_i|x_a|/N_i\le C(N/n)^r/r!\). For a fixed color, the factors use consecutive previous counts starting at \((b+e_i)_j\), independently of the word order. Symmetrize the majorant over all words with counts \(r\), then sum over all \(r\) of degree \(m\), including omitted zero activities for the upper bound. At position \(\ell\), summing \((N_j+t(b+c_\ell)_j)/n\) over the next letter gives \(1+t(|b|+\ell)/n\), independently of the previous letters. Subtract the unperturbed majorant for the increment only. This proves (2).

The original row at \(\sigma\) is at most \(\sigma s/(Rq)\). Adding (2) over \(m\) gives at most \(s/q=1-1/q\), so the geometric recursion gives every ratio at most \(q\) by induction from the leaves. The same word sum at the marked edge starts with zero previous counts, hence
\[
 \sum_j t^j A_{h,j}(|x|)\le \frac{n C_0}{h\sigma^h},
 \qquad C_0\ge\max\left(1,\sigma C\sum_{m=2}^{D}
                         \frac{[q(1+\delta)]^m}{m!}\right).         \tag{3}
\]
The \(1/h\) is important. The first bound of (1) and (3) give convergence of the physical logarithm for \(|z|<\sigma\). Exponentiating its formal identity proves nonvanishing there.

Use the finite approximation \(W=-\sum_{h=1}^{H}\sum_{j=0}^p(-1)^j A_{h,j}(x)\). For \(p\ge1\),
\[
 |\log Z_N(x)-W|
 \le \frac{n C_0\sigma^{-H}}{\sigma-1}
   +\frac{C_0D}{\delta}\left(\frac{D}{\delta n}\right)^p
       \sum_{h\ge1}h^p\sigma^{-h}
 \le \frac{n C_0\sigma^{-H}}{\sigma-1} + K(Ap/n)^p.                 \tag{4}
\]
Use \(h^p\rho^{-h}\le (p/(e\log\rho))^p\) and \(\sum_{h\ge1}\rho^{-h}=1/(\rho-1)\). Integers \(K\ge\max(1,C_0 D/(\delta(\rho-1)))\) and \(A\ge\max(1,D\rho/(\delta(\rho-1)))\) suffice.

## Degree choice, representation and bit cost

Take \(T=\lceil\log_2(16K/\epsilon)\rceil\). When \(n<2AT\), compute the matching sum exactly by deletion on the vector \(v\) of remaining populations. Starting with \(U(0)=1\), choose \(i\) with \(v_i>0\) and use
\[
 U(v)=U(v-e_i)-\sum_{a\le v,\ a_i>0}
   \frac{x_a a!}{N^a}\binom{v-e_i}{a-e_i}U(v-a).
\]
There are at most \(\prod_i(N_i+1)\le2^n\le 2^{2AT}\) states. The original \(N\) stays in the weights. For an integer
\[
 Q=\left(\prod_i N_i\right)^D\prod_a \operatorname{den}(x_a)
\]
using common real and imaginary denominators, state denominators divide \(Q^n\). The sum of absolute matching weights is at most \(\exp(\sum_a |x_a|)\le\exp(n)\) by dropping the disjointness restriction and using the first row test. This gives polynomial bit lengths in input size and \(T\). Round the nonzero exact result to the requested relative error.

Otherwise choose the least \(1\le p\le T\) with \((Ap/n)^p\le2^{-T}\). At \(p=T\) it holds. Choose \(H\ge1\) by increasing it until the first error term of (4) is at most \(\epsilon/16\). Both tests can use rational arithmetic and \(H=O(\log(n+1)+T)\). The resulting log error is at most \(\epsilon/8\).

Perform the formal recursion through \(z^H\) and **total** degree \(p\) in \((w_1,\ldots,w_d,u)\). A shift \(w\mapsto w+uc\) preserves total degree exactly. Products and extraction at \(w=0\) cannot move a higher degree into the retained range. The number of monomials in the latter variables is
\[
 M=\binom{d+1+p}{p}.
\]
Shifts by binomial expansion and truncated products each cost polynomial time in \(M,d,H,p\). All activity rows are explicitly supplied. When \(p=1\) this is polynomial in input size. Otherwise minimality gives
\[
 p\log_2\frac{n}{Ap}
 \le \frac{p}{p-1}(p-1)\log_2\frac{n}{A(p-1)}<2T .
\]
Since \(d\le n,\ n\ge2Ap\), \(M\le (2en/p)^p=2^{O_A(T)}\). This gives the required polynomial cost, including when most orders are one or \(n\) is exponentially large in its own input length.

Each activity edge contributes a denominator dividing \(Q\). All shifts use integers. Coefficients at activity degree \(h\) of the ratios have denominators dividing \(Q^h\), and the marked sum including division by \(h\) uses \(h Q^h\). One can use \(H!\,Q^H\) for the final rational sum. Small temporary products before charging an edge require at most one additional \(Q\).

For a numerator bound take the coefficient 1-norm majorant, replacing all signs by plus, \(x\) by \(|x|\), and initially \(u=w_i=1\). At depth at most \(H+1\), every choice factor is at most \(B=2+D(H+2)\) in this majorant. At \(z_0=1/(2(2B)^{D-1})\), every ratio is at most two by the geometric recursion and \(\sum_a a_i|x_a|/N_i\le1\). Thus at degree \(h\le H\) the ratio coefficient norm is at most \(2 z_0^{-h}\). The marked expression costs at most a further \(n(2B)^D\) using \(\sum_a|x_a|\le n\). Intermediate shifted factors and partial products obey the same polynomial bit bound by taking one additional row of depth or multiplying at most \(D+1\) such bounds. Consequently denominator and numerator lengths are polynomial in input length and \(T\). This argument permits exact rational operations even for severe cancellation.

Finally \(|W|=O(n+1)\) by (1), (3), (4). Choose an integer \(m\ge0\) by exact comparisons so \(|W|/2^m\le1\) with \(m=O(\log(n+1))\). Evaluate \(\exp(W/2^m)\) by rational Taylor expansion to relative error \(\gamma=\epsilon 2^{-m-8}\) and round to relative error \(\gamma\). Degree \(O(m+\log(1/\epsilon))\) suffices since the modulus is at least \(e^{-1}\) and the tail is at most \(2/(k+1)!\) after degree \(k\ge1\). Square \(m\) times, rounding after each step to relative error \(\gamma\). Store a common signed binary exponent and round both components after normalizing by the larger absolute component. This uses \(O(T+m)\) mantissa bits, and exponent magnitude \(O(n+1)\). Multiplicative perturbations have total multiplicity at most \(3\cdot2^m\) after squaring. Combining with (4), relative error is at most \(\exp(\epsilon/8+3\cdot2^m\gamma)-1<\epsilon\). This also handles arbitrarily large complex phase.

## Transfer and limitations

For a reduced target \(0\le N'\le N\), remove zero coordinates and put \(x'_a=x_a(N'/N)^a\). The dense bound holds with \(n'=\sum N'_i\), since \(n'\le n\), and each active row can only decrease. The empty target is trivial. This covers the shifted problems for individual derivatives when the corresponding marker formula applies. The result assumes fixed density and slack constants, explicit rational inputs, scaled output and variable precision. It gives no guarantee for arbitrary complex cancellation outside the promise or for fixed machine precision.

## Exact algebra check

The [small independent comparison](dense_crit_check.py) uses \(N=(1,2,1)\), six compositions through degree four and activity degrees through three. Some edges are impossible before scaling. At eleven distinct integers \(k\), exact matching recursion for \(Z_{kN}(kzx)\) gives the same coefficients of \(-k^{-1}\log Z_{kN}(kzx)\) as \(F_h(1/k)\). The degree bound \(1+(D-1)h\le10\) makes these eleven points sufficient for polynomial interpolation. The [run](dense_crit_check.log) also checks the remainders and the degree-two truncation in \((w,u)\) for this instance.
