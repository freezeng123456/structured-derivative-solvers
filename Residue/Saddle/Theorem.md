# Relative mixed derivatives even under extensive cancellation

Private proposed result, 13 December 2026. This is a statement about derivatives at a point, with the coefficients explicitly supplied. The known ingredients include zero-free expansions of matching polynomials, a mean-field saddle and its Gaussian correction. The issue here is a finite-count error certificate. No external review or priority claim.

## Statement

Use positive integer orders \(N=(N_1,\ldots,N_d)\). Write \(x_a\) for complex parameters indexed by nonnegative integer vectors \(a\) of degrees \(2\le |a|\le D\). All powers of vectors are multi-index powers. Put
\[
 Z_N(x)=N![z^N]\exp\left(\sum_i z_i-\sum_a x_a (z/N)^a\right).
\]
In particular a polynomial exponent with nonzero linear coefficients \(c_i\) and higher coefficients \(w_a\) gives the desired mixed derivative as \(c^N Z_N(x)\) at \(x_a=-w_a(N/c)^a\). A constant term adds a known scalar exponential. Zero order coordinates can be set to zero first. For the bit bounds assume explicit Gaussian rational input with fixed margins. Complex relative error is measured by the modulus of the error divided by the modulus of the requested output, with a common binary scale. The sign convention makes the positive real \(x\) direction the one with cancellations.

Define \(r\) by its branch at zero and set
\[
 r_i=1+\frac1{N_i}\sum_a a_i x_a r^a,\qquad
 S=\sum_i N_i(r_i-1-\log r_i)-\sum_a x_a r^a,\qquad
 B_{ij}=\frac1{N_i}\sum_a a_i(a_j-\delta_{ij})x_a r^a .
\]
Here \(r\) is the stationary point of the displayed expression for \(S\). Thus \(\partial_{x_a} S=-r^a\).

**Formal theorem.** For scaling by an integer \(k\ge1\), there are series \(L_j(x)\) independent of \(k\), all with **nonnegative coefficients**, such that
\[
 \log Z_{kN}(kx)=kS+\sum_{j\ge1}(-1)^{j-1} k^{1-j} L_j,\qquad
 L_1=-\tfrac12\log\det(I-B).                                      \tag{1}
\]
The equality is coefficientwise in \(x\), finite at each total degree. For every \(p\ge0\) the remainder after \(L_p\), multiplied by \((-1)^p\), is coefficientwise between zero and \(k^{-p} L_{p+1}\). The convention \(p=0\) keeps only \(kS\). In particular
\[
                  0\ \preceq\ \log Z_N-S\ \preceq\ L_1.          \tag{2}
\]
Writing \([h]\) for the homogeneous part of degree \(h\ge1\) in the activities and \(m=\min_i N_i\),
\[
 [h] L_{p+1}\ \preceq\
 \frac{(Dh)^{2p}}{(p+1)!\,m^p}\,[h] L_1 .                         \tag{3}
\]

**A usable domain.** Choose \(R>1,\ 0<s\le1,\ q=1+s,\ 0\le\eta<1\). Require, for every \(i\),
\[
 \frac R{N_i}\sum_a a_i |x_a|q^{|a|}\le s,\qquad
 \frac R{N_i}\sum_a (|a|-1)a_i |x_a|q^{|a|}\le\eta .               \tag{4}
\]
The conditions are sufficient only. On \(|y_a|\le R|x_a|\) the branch and log are analytic in the active variables, \(Z_N\ne0\), and \(L_1(R|x|)\le C=-\tfrac d2\log(1-\eta)\). Three consequences at \(k=1\) are

* Retaining \(S(x)\) exactly and only total degrees through \(K\) of \(\log Z_N-S\) costs at most \(C R^{-K-1}\) in absolute **log** error, independently of all orders.
* Keeping \(S\) and \(L_1,\ldots,L_p\) in (1), evaluated at the actual activities, has log error at most
\[
  \frac{C}{(p+1)!}\left(\frac{D^2}{m}\right)^p
            \left(\frac{2p}{e\log R}\right)^{2p},\qquad p\ge1.      \tag{5}
\]
For \(p=0\) the bound is \(C\). The bounds control complex modulus, including for negative or imaginary input coefficients. A log error of modulus \(\epsilon\) costs relative error at most \(e^\epsilon-1\).
* Every ordinary coefficient derivative of the original exponential is a shifted problem. For a marker monomial \(z^a\) its derivative equals \((N)_a\) times the mixed derivative at \(N-a\), with zero for negative orders. Products of markers use the sum of their exponents. After the substitution above each test in (4) contains \(N^{a-e_i}\) in its summands, so the same certificate works for all smaller targets after dropping vanished coordinates. This gives relative accuracy even for small individual gradients. The quantity \(m\) in (5) must be recomputed.

There is no assertion about a relative approximation at arbitrary complex coefficients. The result uses the margin in (4). At large \(m\), (5) permits accuracy exponential in \(m\) for fixed \(D,R,d,\eta\), by taking a sufficiently small positive multiple of \(m\) terms. It does not assert convergence of the infinite expansion in inverse multiplicity.

## Proof of the coefficient inequalities

Use an auxiliary \(u=1/k\). For each type \(i\), take \(kN_i\) labeled vertices. A potential edge of composition \(a\) is an unordered subset of the prescribed color counts. Give it weight \(-k x_a a!/(kN)^a\). The sum over matchings equals \(Z_{kN}(kx)\) by assigning vertices to the chosen edges, with each unmatched vertex carrying weight one.

Delete an ordered list of vertices with counts \(h\). For a specified remaining vertex of type \(i\), let \(P_i(h)\) be the partition function after also deleting that vertex divided by the partition function before its deletion. Splitting on the incident edge and telescoping successive deletion ratios gives
\[
 P_i(h)=\left(1-\sum_{a:a_i>0}\frac{a_i x_a}{N_i}
       \prod_{\ell=1}^{|a|-1}
       \left(1-u\frac{b_{\ell,j_\ell}}{N_{j_\ell}}\right)
                  P_{j_\ell}(b_\ell)\right)^{-1}.                \tag{6}
\]
The sequence \(j_1,\ldots,j_{|a|-1}\) lists \(a-e_i\) in any fixed order. The vector \(b_\ell=h+e_i+\sum_{t<\ell}e_{j_t}\) counts previous deletions, including the root. The factors before each \(P\) count remaining choices divided by the original number of vertices of that type. The factorial of the edge cancels the ordering of those choices except for the \(a_i\) choices of root position. Impossible choices have a zero factor and can be omitted.

Use (6) formally for all \(h\) by geometric expansion. A coefficient of degree \(t\) depends only on descendants of smaller activity degree, so this defines polynomials in \(u\) for every \(h\). For physical \(u=1/k\), histories going outside the allowed range first meet a factor zero, hence this continuation does not change the answer. At \(u=0\), (6) gives \(P_i=r_i\), since \(1/r_i=1-\sum_a a_i x_a r^{a-e_i}/N_i\).

Similarly, distinguishing an edge yields
\[
 -\partial_{x_a}\log Z_{kN}(kx)=k M_a(u),\qquad
 M_a(u)=\prod_{\ell=1}^{|a|}
     \left(1-u\frac{b_{\ell,j_\ell}}{N_{j_\ell}}\right)P_{j_\ell}(b_\ell),
                                                                    \tag{7}
\]
now listing all of \(a\), with \(b_\ell=\sum_{t<\ell}e_{j_t}\). In particular \(M_a(0)=r^a\). Recover the homogeneous log part of degree \(h\) by multiplying each derivative by \(x_a\), summing and dividing by \(h\).

Each term contributing in this last formula to degree \(h\), before the common minus sign and factor \(k\), is a nonnegative monomial times a product
\[
                         \prod_{\ell}(1-u c_\ell)
\]
with at most \(Dh\) factors and \(0\le c_\ell\le Dh/m\). Indeed there is one distinguished edge and \(h-1\) occurrences in geometric expansions. A history along a path counts at most all vertices so introduced. Its first illegal choice for \(u=1/k\) has \(u c_\ell=1\). Order factors with ancestors and earlier positions first. Even if later factors would be negative, every prefix product belongs to \([0,1]\).

Let \(E_j\) be the elementary symmetric sum of the \(c_\ell\). After terms through degree \(p\) in this product the signed remainder is
\[
 u^{p+1}\sum_{i_1<\cdots<i_{p+1}}
             c_{i_1}\cdots c_{i_{p+1}}\prod_{j<i_1}(1-u c_j).
\]
This follows by expanding factors from the right until the \((p+1)\)-st selection. It lies between zero and \(u^{p+1}E_{p+1}\). The coefficient of \(u^0\) gives \(S\) by stationarity and the value at the origin. The coefficients \(E_j\) give the series \(L_j\) and prove the alternating bounds. Finally \(E_{p+1}\le E_1^{p+1}/(p+1)!\) and \(E_1\le(Dh)^2/m\), proving (3).

## Determinant and higher corrections by one Gaussian integral

Here is a direct identification that also computes the series needed in (5). Work first with complex \(x\) sufficiently close to zero. Coefficient extraction on \(z_i=kN_i r_i e^{i\theta_i}\), divided by the corresponding integral at zero activities, gives
\[
 Z_{kN}(kx)e^{-kS}=
 \frac{\int_{[-\pi,\pi]^d}\exp(k\Phi_x(\theta))\,d\theta}
      {\int_{[-\pi,\pi]^d}\exp(k\Phi_0(\theta))\,d\theta},\quad
 \Phi_x=\sum_i N_i r_i(e^{i\theta_i}-1)
          -\sum_a x_a r^a(e^{i a\cdot\theta}-1)-iN\cdot\theta .
\]
The linear term vanishes. The negative Hessian is \(H=\operatorname{diag}(N)(I-B)\), symmetric by definition. At zero activities the real part of the exponent is bounded by a negative multiple of \(\|\theta\|^2\). This persists uniformly near zero by a uniform second-derivative bound on the perturbation and its zero value and gradient at the origin. Thus scaling \(\theta=Y/\sqrt{k}\) and integrating the limit gives \(\det(I-B)^{-1/2}\). The branch equals one at zero. The calculation is analytic also for complex \(x\) near zero by domination. Uniform convergence on a closed polydisk about zero permits coefficient comparison of the log by Cauchy's formula. This identifies \(L_1\) in (1).

More explicitly use a formal parameter \(v=k^{-1/2}\), and write
\[
 G_x(v)=\mathbb E_H\exp\left(
 \sum_{j\ge3}\frac{i^j v^{j-2}}{j!}
  \left[\sum_i N_i r_i Y_i^j-\sum_a x_a r^a(a\cdot Y)^j\right]\right),
\]
where \(\mathbb E_H\) takes Gaussian moments with covariance \(H^{-1}\) by pairings. Then for \(j\ge1\)
\[
 (-1)^j L_{j+1}=[v^{2j}]\big(\log G_x(v)-\log G_0(v)\big).          \tag{8}
\]
The subtraction includes the factorial normalization of the target. No infinite Gaussian exponential series needs to converge.

To justify (8), expand through a fixed order \(l\) in \(v\) after the scaling. On \(\|Y\|\le k^{1/12}\) the exponent beyond the quadratic is \(O(v\|Y\|^3)\), uniformly bounded. Its Taylor remainder after order \(l\) is bounded by \(C_l v^{l+1}(1+\|Y\|)^{l+3}\). Expanding its exponential with the ordinary remainder bound leaves \(v^{l+1}\) times a fixed polynomial bound in \(1+\|Y\|\), integrable against the dominating Gaussian. Outside this region both integrals and every retained Gaussian moment tail decay faster than any inverse power after scaling. Odd orders integrate to zero. Uniformity near zero and Cauchy's formula again identify coefficients by uniqueness of the finite asymptotics of each activity coefficient. This proves the formula first as a power series identity.

For the stated domain, iteration from \(r=\mathbf 1\) gives its nonnegative formal coefficients and bounds their absolute sums by \(q\) at \(R|x|\), by (4). The Jacobian \(J\) of this iteration at the positive solution satisfies
\[
 \operatorname{diag}(r)^{-1}(I-J)\operatorname{diag}(r)
                    =\operatorname{diag}(r)^{-1}(I-B).
\]
Indeed \(J_{ij}r_j=B_{ij}+\delta_{ij}(r_i-1)\). Thus the similar nonnegative Jacobian has row sums at most \(1-(1-\eta)/q\) there. More directly the fixed-point map sends the entire complex sup-norm ball of radius \(q\) into itself with Jacobian row norm at most \((s+\eta)/q<1\), by summing the two bounds in (4). Thus iteration converges geometrically. The differences at complex arguments are dominated by the positive differences coefficientwise. Moreover \(r_i=1/(1-\sum_a a_i x_a r^{a-e_i}/N_i)\) never vanishes on the polydisk, with the sum in its denominator bounded in modulus by \(s/q\). The implicit function and determinant formulas continue analytically, since \(|B|\) is entrywise bounded by the matrix at the positive endpoint and that matrix has row sums at most \(\eta\). Absolute values of complex matrices here are entrywise.

The trace expansion \(L_1=\frac12\sum_{\ell\ge1}\operatorname{tr}(B^\ell)/\ell\) gives \(L_1(R|x|)\le C\). The correction in (2) converges absolutely there. Exponentiating the formal identity now proves nonvanishing on the polydisk, with analytic logarithm extending locally at boundary points. Formula (3) gives convergence of each \(L_j\) on any slightly smaller polydisk and proves (8) there by continuation. Inserting \(R^{-h}\) and maximizing \(h^{2p} R^{-h}\) gives (5). For the first truncation rule use the same reasoning on total degrees \(h>K\) of (2).

## Algorithms and scope

For **activity truncation**, introduce the scalar \(t\) and compute exactly through \(t^K\)
\[
 Z_N(tx)=\sum_{u\ge0}
   \frac{(-t)^{|u|}x^u}{\prod_a u_a!}
   \prod_i\frac{(N_i)_{\sum_a a_i u_a}}{N_i^{\sum_a a_i u_a}}.
\]
A falling factorial beyond its order vanishes. Compute \(\log Z_N(tx)\) by series division and integration, and \(S(tx)\) by the fixed point recurrence, or integrate its derivative. Subtract exactly in these series before evaluating the polynomial at \(t=1\). Then add \(S(x)\) at high precision. For fixed support and degree the number of arithmetic operations for series coefficients is polynomial in \(K\), independent of \(N\). Coefficient bit sizes are polynomial in the binary data and \(K\) by clearing input denominators to powers \(O(DK)\) and using factorial denominators. Computing \(S(x)\) needs extra absolute precision for multiplication by the binary orders. Under fixed margins in (4) the geometric rate above and polynomial guard bits suffice. Iterating with rational rounding introduces at worst a bounded derivative factor per step on a small enlarged box, so a linear number of extra bits in the iteration count suffices. Basic log and exponent evaluation with scaled output use the [same bit estimates as for positive coefficients](../Fiber/BitReview.md), with argument reduction for the complex phase. Errors in the large leading term must be controlled in absolute log units.

For **inverse multiplicity truncation**, solve for \(r\), compute the log determinant using its branch at zero, for example by the trace series, and use (8). Through \(v^{2(p-1)}\) only Gaussian moments of total degree at most \(6(p-1)\) occur. Successive contraction with the covariance computes each moment from lower ones. This has polynomial arithmetic cost for fixed \(d\) as \(p\) grows, and for fixed \(p\) as \(d\) grows, up to input-dependent arithmetic and the requested precision. Finite Gaussian polynomials may suffer cancellation. The proof provides a truncation error, separate from roundoff. The first correction alone requires no higher Gaussian moments. The [independent internal derivation](MeanCrit.md) sharpens the constant in (3) from \(D^2\) to \(D(D-1)/2\).

The two procedures exploit different parameters. The first removes multiplicity from the degree of a logarithmic expansion. The second can be used at large multiplicities without enumerating all low-degree edge-count vectors. Neither procedure expands the original function in directional derivatives or replaces it by Gaussian smoothing. Gaussian moments in (8) evaluate an auxiliary polynomial exactly.

