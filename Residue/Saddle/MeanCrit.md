# Finite multiplicities, cavity ratios and a determinant bound

Internal mathematical review. I reconstructed the cavity bound from the statement, then tested the proposed determinant refinement. Both hold. The determinant calculation below is formal and uses no saddle approximation. This note does not establish a fast implementation, numerical stability or novelty.

## 1. Statement

Let \(N_i\ge1\) be integers, \(i=1,\ldots,d\), and let \(a\) range over a finite collection of nonnegative multi-indices with \(2\le |a|\le D\). Write \(N!=\prod_i N_i!\), \(N^a=\prod_i N_i^{a_i}\), and \(Nr=(N_i r_i)_i\). Take complex \(w_a\) and define
\[
 Z_N(t)=N![u^N]\exp\left(\sum_i u_i+t\sum_a w_a u^a\right).
\]
For \(R>1,\ 0<s\le1,\ q=1+s\), put
\[
 C_{ia}=R q^{|a|}a_i |w_a| N^a/N_i,\qquad
 K_{ij}=\sum_a C_{ia}(a_j-\delta_{ij}).
\]
Assume \(\sum_a C_{ia}\le s\) and \(\sum_j K_{ij}\le\eta<1\) for every \(i\). Set \(L=D-1\) and \(\beta=\min(\eta,sL)\), so \(K\ge0\) and \(\|K\|_\infty\le\beta\) in the row-sum norm.

On \(|t|\le R\), \(Z_N\ne0\) and the fixed point
\[
 r_i^{-1}=1+t\sum_{a:a_i>0}a_i w_a (Nr)^{a-e_i}
\]
exists analytically with \(r_i(0)=1\). Choose logs by continuation from zero. For
\[
 S=\sum_i N_i (r_i-1-\log r_i)+t\sum_a w_a(Nr)^a,\qquad
 \Delta=\log Z_N-S,\qquad \rho=|t|/R,
\]
the direct cavity bound and the sharper determinant bound respectively give
\[
 |\Delta(t)|\le \frac{s dL\rho}{1-\rho\beta},
 \qquad
 \sum_{n\ge1}|[t^n]\Delta|\,|t|^n
 \le -\frac d2\log(1-\rho\beta).
\]
In particular the proposed \(sDd/(1-\eta)^2\) holds without restrictions on how \(N_i\) are encoded.

## 2. Direct cavity proof

Use \(N_i\) labelled vertices of color \(i\). Give each subset of color counts \(a\) weight \(t\,a!\,w_a\). Then \(Z_N\) is the weighted sum of disjoint families of these subsets, with uncovered vertices allowed. Indeed \(k_a\) edges of each type use \(m=\sum_a k_a a\) vertices by color and contribute \(\prod_i (N_i)_{\underline{m_i}}\prod_a (t w_a)^{k_a}/k_a!\), as in the exponential coefficient. In particular repeated colors incur the factorial stated above.

Write \(Z(H)\) for the partition function after deleting vertices \(H\). For \(u\notin H\) of color \(i\) set \(p_u(H)=Z(H\cup\{u\})/Z(H)\). For an ordered color list of counts \(b\), let \(P_b(H)\) be the expected product of ratios on independent draws, one vertex uniformly with replacement from each requested full color class. The ratio for each draw is taken after deleting \(H\) and all previous draws. A hit on any deleted vertex sets the whole product to zero, with no further ratios evaluated. For distinct surviving draws, the product telescopes.

Splitting on the edge covering \(u\), or leaving \(u\) uncovered, yields
\[
 p_u(H)^{-1}=1+t\sum_{a:a_i>0} a_i w_a N^{a-e_i} P_{a-e_i}(H\cup\{u\}).
\]
The \(a_i\) occurs because each residual subset has \((a-e_i)!\) orderings. The right side is initially interpreted as \(Z(H)/Z(H\cup\{u\})\). Induct on the number of remaining vertices, starting at \(Z(V)=1\) when all are deleted. If earlier ratios are bounded by \(q\), the term added to 1 has modulus at most \(\rho s/q<1\). Thus \(Z(H)\ne0\) and \(|p_u(H)|\le q\).

Replacing each \(P_{a-e_i}\) by the corresponding monomial gives the fixed point map. It maps \(\|r\|_\infty\le q\) to itself. Telescoping products and multiplying by the two reciprocal bounds \(q^2\) gives Lipschitz matrix \(\rho K\), hence a contraction. Analyticity follows from iteration on the open disk and the implicit function theorem on the boundary. The fixed point has no zero coordinates.

Let \(\delta_i(h)\) be the maximum of \(|p_u(H)-r_i|/q\) over legal \(u\) of color \(i\) and \(|H|\le h\). Put \(v_i=1/N_i\). A child of color \(j\) in the ratio recurrence sees at most \(h+L\) deletions including the root and previous draws. Its conditional chance of a forbidden hit, given no previous hit, is at most \((h+L)/N_j\). Telescoping normalized products on success and bounding the probability of failure by the union bound gives, componentwise,
\[
 \delta(h)\le\rho K\{\delta(h+L)+(h+L)v\}.
\]
The reciprocal normalization here contributes \(q^2/q=q\), giving exactly \(C_{ia}\) after multiplying by \(q^{|a|-1}\). Since \(N_i K_{ij}=N_j K_{ji}\), we have \(N^\top K\le\beta N^\top\). Iterate from \(h=L\), using \(\delta_i\le2\) for the vanishing remainder and \(N^\top v=d\). This gives
\[
 N^\top\delta(L)\le dL\sum_{k\ge1}(k+1)(\rho\beta)^k.
\]

Differentiating by marking a single edge gives \((\log Z_N)'=\sum_a w_a N^a P_a(\varnothing)\). Stationarity of \(S\) in each \(r_i\) gives \(S'=\sum_a w_a N^a r^a\). At most \(L\) positions precede any draw in \(P_a\), so the same product estimate gives
\[
 R|\Delta'|\le\sum_i N_i\sum_a C_{ia}\{\delta_i(L)+L/N_i\}
 \le s dL/(1-\rho\beta)^2.
\]
Radial integration proves the first bound.

## 3. Formal determinant comparison

Regard \(x_a=-t w_a N^a\) as independent formal variables, and define the corresponding \(Z,S,\Delta\) by substitution. In particular \(S=\sum_i N_i(r_i-1-\log r_i)-\sum_a x_a r^a\). Put
\[
 r_i=1+\sum_a a_i x_a r^a/N_i,\qquad
 B_{ij}=\sum_a a_i(a_j-\delta_{ij})x_a r^a/N_i,\qquad
 F=-\tfrac12\log\det(I-B).
\]
Then, in coefficientwise order,
\[
                     0\preceq\Delta\preceq F.
\]
This also holds after any formal partial differentiation. For each fixed coefficient the upper comparison is the exact limit of the discrepancy when \(N\mapsto kN,\ x\mapsto kx\) and \(k\to\infty\).

### 3.1. Deleted counts and a first-order bound

Let \(h\in\mathbb N^d\) denote counts already deleted. For any ordered list of counts \(b\), write \(j_\ell\) for its colors and \(m_\ell=h+\sum_{p<\ell}e_{j_p}\). Introduce an indeterminate \(z\) and define
\[
 T_b(h;z)=\prod_{\ell=1}^{|b|}
       \left(1-z\frac{(m_\ell)_{j_\ell}}{N_{j_\ell}}\right)
       p_{j_\ell}(m_\ell;z),\qquad
 p_i(h;z)=\left(1-\sum_{a:a_i>0}
  \frac{a_i x_a}{N_i}T_{a-e_i}(h+e_i;z)\right)^{-1}.
\]
The explicit \(x_a\) makes the recursion well-defined by total degree, even for impossible counts. Each coefficient is polynomial in \(z\). At \(z=1\) and legal counts, the factors give conditional chances of a permitted draw times the exact ratios, by color symmetry. An impossible continuation is multiplied by zero. At \(z=0\), \(p_i(h;0)=r_i\) and \(T_b(h;0)=r^b\). At \(z=1/k\) the same interpretation holds with \(kN,kx\).

Expand all reciprocals geometrically. Each coefficient of \(T_a(0;z)\) is a finite sum of nonnegative weights times products \(\prod_\ell(1-z c_\ell)\) with \(c_\ell\ge0\). Along any branch a count increases one unit at a time. The root list starts at zero, and a recursive root has already been counted by its parent draw when its descendants are considered. Thus if any \(c_\ell>1\), some factor on that branch has \(c=1\). In particular the product at 1 then vanishes. Otherwise all factors lie in \([0,1]\) at 1. In both cases
\[
 0\le 1-\prod_\ell(1-c_\ell)\le \sum_\ell c_\ell.
\]
This argument includes edges with \(a_i>N_i\). It does not require the factors at unrelated branches to describe independent physical collision events. Marking an edge and differentiating the stationary action now give
\[
 0\preceq \partial_{x_a}\Delta
 =r^a-T_a(0;1)
 \preceq -\partial_z T_a(0;0).
\]
For scaled data the derivative with respect to the unscaled \(x_a\) equals \(k[r^a-T_a(0;1/k)]\), which converges coefficientwise to the same right side.

### 3.2. Identification of the derivative with a determinant

Write \(p_i(h;z)=r_i(1-z\,U_i(h)+O(z^2))\) and \(A_i(h)=h_i/N_i+U_i(h)\). Set
\[
 H=\operatorname{diag}(N_i),\quad P=(I-B)^{-1},\quad
 M=PH^{-1}=(H-HB)^{-1},\qquad
 c_{ia}=a_i x_a r^a/N_i.
\]
The matrix \(M\) is symmetric by \(N_i B_{ij}=N_j B_{ji}\). Expanding the reciprocal gives
\[
 A_i(h)=h_i/N_i+\sum_{a:a_i>0} c_{ia}
 \sum_{\ell\text{ in }a-e_i} A_{j_\ell}
 \left(h+e_i+\sum_{p<\ell} e_{j_p}\right).
\]
This linear recursion determines each total degree from lower ones. Its solution is
\[
 A(h)=Mh+b,\qquad
 f_a=\tfrac12(a^\top M a-\sum_i a_i M_{ii}),\quad
 g_i=\sum_a c_{ia}f_a,\qquad b=Pg.
\]
Indeed the coefficient of \(h\) obeys \(M=H^{-1}+BM\). The prefix terms in the ordered list with root \(i\) first count every unordered pair of distinct positions once, giving \(f_a\) by symmetry, including pairs of equal colors. The remaining constant equation is \(b=g+Bb\). Applying this formula to the outer list yields
\[
                 -\partial_z T_a(0;0)=r^a(f_a+a^\top b).
\]

For completeness, differentiating the fixed point gives \(d\log r=M\sum_a a r^a\,dx_a\), where logs are entrywise. The diagonal term from differentiating \(r^a\) cancels \(r_i-1\) on the left. Since \(HB=\sum_a (aa^\top-\operatorname{diag}(a))x_a r^a\),
\[
 dF=\tfrac12\operatorname{tr}(P\,dB)
 =\sum_a f_a\,d(x_a r^a)
 =\sum_a r^a(f_a+a^\top b)\,dx_a.
\]
Here \(M\sum_a f_a x_a r^a a=MHg=b\). This proves the comparison and scaled limit, since all series for discrepancies and \(F\) vanish at zero.

## 4. Analytic consequences and gradient tails

At \(x_a=\rho R |w_a| N^a\) the series for \(r\) has nonnegative coefficients and converges with \(r_i\le q\). This follows also by iterating the positive polynomial fixed point starting at 1, bounded above by \(q\) since \(1+\rho s\le q\). Hence \(B\ge0\) and \(\|B\|_\infty\le\rho\beta\). The formal trace expansion now converges absolutely and gives
\[
 F=\tfrac12\sum_{k\ge1}\operatorname{tr}(B^k)/k
 \le -\tfrac d2\log(1-\rho\beta).
\]
Positivity proves the claimed weighted absolute Taylor bound, even before grouping by total degree. At \(t=1\), truncation after degree \(m\) has absolute error at most \(R^{-m-1}[-(d/2)\log(1-\beta)]\) in \(\Delta\).

For the sum of absolute logarithmic weight derivatives of the discarded terms, use \(E=\sum_a x_a\partial_{x_a}\). At the positive evaluation, \(E\log r=P(r-\mathbf1)\) has maximum norm at most \(\rho s/(1-\rho\beta)\). Therefore
\[
 \|EB\|_\infty\le \rho\beta\left(1+\frac{D\rho s}{1-\rho\beta}\right),
 \qquad
 EF\le\frac{d\rho\beta}{2(1-\rho\beta)}
       \left(1+\frac{D\rho s}{1-\rho\beta}\right).
\]
Multiplying the latter at \(\rho=1\) by \(R^{-m-1}\) bounds the sum of absolute tails of \(w_a\partial_{w_a}\Delta\) at \(t=1\). Individual ordinary derivatives, including at zero weights, can instead use the coefficientwise majorant \(\partial_{x_a}F=r^a(f_a+a^\top b)\) with the corresponding chain factor. Direct cavity integration also gives the simpler weighted bound \(R^{-m-1} s dL/(1-\beta)^2\) via the negative-activity specialization, where the coefficient signs of \(\Delta\) are all nonnegative.

## 5. All finite orders and a computable remainder

The same product argument yields a signed hierarchy. Define the scaled formal log by expanding falling factorials before taking the log,
\[
 G(z)=\log Z_{N/z}(x/z)=\sum_{p\ge0} z^{p-1} A_p(N,x).
\]
Here \(Z_N(x)=\sum_k\prod_i (N_i)_{\underline{\sum_a k_a a_i}}\prod_a(-x_a/N^a)^{k_a}/k_a!\) with \(k\) indexed by edge types. Coefficients in \(x\) are Laurent polynomials in \(z\). For \(z=1/k\), \(k\) any positive integer, marking one edge gives \(\partial_{x_a} G(z)=-T_a(0;z)/z\), hence the identity holds formally. This proves the stated lower bound on powers of \(z\), \(A_0=S,\ A_1=F\), and \(A_p=(-1)^{p-1}F_p\) with \(F_p\succeq0\) for all \(p\ge1\). Write \(F_1=F\).

For \(p\ge1\), coefficientwise,
\[
 0\preceq(-1)^p\left(\Delta-\sum_{j=1}^p(-1)^{j-1}F_j\right)
 \preceq F_{p+1}.
\]
In each tree term this is precisely the alternating truncation of \(1-\prod(1-c_\ell)\) at elementary symmetric degree \(p\). For \(c_\ell\in[0,1]\) it is the usual inclusion-exclusion bound, applied to independent auxiliary Bernoulli events. If a factor has \(c=1\), the signed error is exactly \(e_p\) of the other \(c\)'s, bounded by \(e_{p+1}\) of all of them, even when some exceed 1.

For a coefficient of total degree \(n\ge1\), the marked outer list and subsequent lists contain at most \(1+nL\) draws in total. Each forbidden label in a prefix belongs to an earlier draw, including earlier siblings and the recursive root. Thus \(\sum_\ell c_\ell\le\binom{1+nL}{2}/N_{\min}\le\gamma n^2\), where \(N_{\min}=\min_i N_i\) and \(\gamma=D(D-1)/(2N_{\min})\). Since \(e_{p+1}(c)\le(\sum c)^{p+1}/(p+1)!\), for \(|\nu|=n\)
\[
 [x^\nu] F_{p+1}\le \frac{(\gamma n^2)^p}{(p+1)!}[x^\nu]F.
\]
This follows on the marked series and transfers to each coefficient by differentiating in any variable present. Consequently at \(|t|\le1\) the absolute remainder after \(p\) terms is at most
\[
 \frac{-d\log(1-\beta)}2\,
 \frac{\gamma^p}{(p+1)!}
 \left(\frac{2p}{e\log R}\right)^{2p}.
\]
Indeed maximize \(n^{2p}R^{-n}\) over positive real \(n\). For the sum of absolute logarithmic weight derivative errors replace \(2p\) in both occurrences inside the last power by \(2p+1\). A sharper bound can use \(F\) directly at the positive arguments \(R|w_a|N^a\). For fixed \(p\), this gives explicit \(O(N_{\min}^{-p})\) errors under fixed \(s,\eta,R,D,d\). There is no claim that the full series in \(p\) converges at \(z=1\).

### 5.1. Evaluation without integrating a gradient

The following identities allow computation of \(A_p,\ p\ge2\), from the cavity polynomials. Regard \(N_i\) as formal parameters, and set
\[
 \mathcal D_i=\partial_{N_i}+\sum_a(a_i x_a/N_i)\partial_{x_a}.
\]
It differentiates at fixed \(x_a/N^a\). Deleting a vertex of color \(i\) from the scaled problem changes \(N_i\) to \(N_i-z\), holding these ratios fixed. Therefore
\[
 \log p_i(0;z)=(\exp(-z\mathcal D_i)-1)G(z),\qquad
 \mathcal D_i A_p=-[z^p]\frac{z\mathcal D_i}{1-\exp(-z\mathcal D_i)}\log p_i(0;z).
\]
The fraction denotes the scalar power series \(u/(1-e^{-u})=1+u/2+u^2/12+\cdots\) with \(u=z\mathcal D_i\). The shift identity follows for all sufficiently large integer scalings and hence as an identity on the Laurent polynomials with \(x_a/N^a\) held fixed. By simultaneous scaling of \(N,x\), \(A_p\) is homogeneous of degree \(1-p\). Thus
\[
 \partial_{x_a}A_p=-[z^p]T_a(0;z),\qquad
 (1-p)A_p=\sum_i N_i\mathcal D_i A_p-\sum_a(|a|-1)x_a\partial_{x_a}A_p .
\]
The denominator vanishes for \(p=1\), which is exactly the order handled by the determinant.

To compute the needed cavity coefficients, \([z^j]p_i(h;z)/r_i\) is a polynomial in \(h\) of total degree at most \(j\). This holds inductively in total \(x\)-degree because each factor linear in \(z\) introduces at most one power of \(h\), and translations preserve degree. At order \(j>0\) the unknown normalized coefficient \(u_i(h)\) appears linearly,
\[
 u_i(h)=\text{known terms}+
 \sum_{a:a_i>0} c_{ia}
 \sum_{\ell\text{ in }a-e_i}
 u_{j_\ell}\left(h+e_i+\sum_{p<\ell} e_{j_p}\right).
\]
For any monomial of a fixed \(h\)-degree, translation preserves its coefficient up to contributions from higher degrees. Descending in degree therefore requires the common linear system \(I-B\) for each monomial. Directional derivatives in \(\mathcal D_i\) can be obtained by working with truncated series in the change to \(N_i\), with \(x_a/N^a\) held fixed. For a fixed order this is a finite computation with at most \(\binom{d+j}{j}\) monomials per cavity component at order \(j\). This represents an algebraic method. Cancellation in the shifts, solves and final combination still needs a separate numerical analysis.

### 5.2. Independent finite check

The local script [mean_crit_check.py](mean_crit_check.py) compares the direct factorial expansion with the recursion in variables \(y_a=x_a/N^a\). At fixed \(y\), the scaled partition function coefficients are polynomials in \(N\) of degree at most \(nD\) at total edge degree \(n\), so exact interpolation recovers the required shift derivatives. The [recorded run](mean_crit_check.log) covered 34 nonconstant monomials of degree at most 3 for \(N=(1,2)\) and edge counts \((2,0),(1,1),(0,3),(2,2)\), through order 4. All marked and Euler identities held, including the order-1 compatibility identity whose coefficient on the left is zero. The positive-order signs and alternating error bounds also held. This checks the formulas with rational arithmetic and includes edges that cannot fit in the finite population.
