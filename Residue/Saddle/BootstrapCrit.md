# A uniform correction for positive bounded-rank interactions

Private independent internal check, 13 December 2026. I find the proposed bound valid. The proof below uses only one high moment and a first moment. It allows independent complex perturbations and improves the factor \(d\) when few colors carry substantial activity. This is an analytic result. It gives no fixed-precision stability bound or runtime guarantee.

## Statement

Let \(N_i\ge1\) be integers, \(1\le i\le d\), and let the finite list of interactions satisfy \(2\le |a|\le k+1\). Put
\[
 m_i(y)=\sum_a a_i|y_a|/N_i,\quad m(y)=\max_i m_i(y),\quad
 L(y)=\sum_i m_i(y).
\]
Fix \(k\ge1\) and finite \(M>0\), with \(M<k^k/(k-1)^{k+1}\) if \(k>1\). There are constants \(\epsilon,C>0\) depending only on \(k,M\) such that throughout the convex open set
\[
 \mathcal U=\{y=b+e:\ b\ge0,\ m(b)\le M,\ m(e)<\epsilon\}
\]
the following branches at zero are holomorphic, with \(Z\ne0\) and all \(r_i\ne0\):
\[
 Z=N![z^N]\exp\!\left(\sum_i z_i+\sum_a y_a(z/N)^a\right),
 \qquad r_i^{-1}=1+\sum_{a:a_i>0}a_i y_a r^{a-e_i}/N_i,\quad r_i(0)=1,
\]
\[
 S=\sum_i N_i(r_i-1-\log r_i)+\sum_a y_a r^a,\qquad \Delta=\log Z-S.
\]
Here \(e_i\) is a unit vector and factorials of vectors are products. Both logs start at zero. For every complex direction \(v\),
\[
 |D_v\Delta(y)|\le C\{L(v)+m(v)L(y)\},\qquad |\Delta(y)|\le C L(y).       \tag{1}
\]
In particular \(y=tx\) for \(x\ge0,\ m(x)\le M\) belongs to \(\mathcal U\) if \(\operatorname{dist}(t,[0,1])<\epsilon/(M+1)\). Both \(\Delta(tx)\) and its \(t\)-derivative are \(O_{k,M}(d)\) there. Constants denoted by \(C\) below can increase.

## 1. Uniform contraction in one scalar coordinate per message

Let \(I=[(1+M)^{-1},1]\), fix small \(\delta>0\), and use
\[
 \phi'(u)=1/(u\sqrt{1-u+\delta}),\qquad \psi=\phi^{-1},\qquad J=\phi(I).
\]
Choose any real integration constant. These maps are analytic on neighborhoods of the corresponding compact real intervals, by the nonzero derivative and strict real monotonicity. Write \(w_{ia}=a_i y_a/N_i\), omitting terms with \(a_i=0\). Fix an ordered word \(j(a,s)\), \(1\le s\le |a|-1\), of content \(a-e_i\). Temporarily allow independent potential inputs \(z_{as}\) at every occurrence. Consider the row map
\[
 F_i(z)=\phi(\theta),\qquad
 \theta=(1+\sum_a w_{ia}p_a)^{-1},\qquad p_a=\prod_s u_{as},\quad u_{as}=\psi(z_{as}).
\]
This argument also permits arbitrary thinning of each \(w_{ia}\) by a real factor in \([0,1]\). The derivative is
\[
 \partial_{as} F_i=-\frac{\theta w_{ia}p_a}{\sqrt{1-\theta+\delta}}
                               \sqrt{1-u_{as}+\delta}.                 \tag{2}
\]
For nonnegative row weights of sum at most \(M\) and inputs in \(J\), \(\theta\in I\). Write \(B=\sum_a w_{ia}p_a\). Padding by ones to length \(k\), concavity of \(q\mapsto\sqrt{1-\exp(q)}\) on \(q\le0\) gives
\[
 \sum_s\sqrt{1-u_{as}}\le k\sqrt{1-p_a^{1/k}}.
\]
The function \(p\mapsto p\sqrt{1-p^{1/k}}\) is concave on \([0,1]\), directly by differentiation. Apply Jensen with weights \(w_{ia}/M\) and remaining mass at zero. Since \(\sqrt{u+\delta}\le\sqrt u+\sqrt\delta\), the sum of the absolute derivatives in (2) is at most
\[
 k\sqrt{1-\theta}\sqrt{1-(B/M)^{1/k}}+ k\sqrt\delta .
\]
The zero row has derivative zero. For \(v=(B/M)^{1/k}\), the square of the first term is \(k^2 M v^k(1-v)/(1+Mv^k)\). Its maximum is strictly below one precisely when \(M\max_{[0,1]} v^k[k^2(1-v)-1]<1\). The latter maximum is zero for \(k=1\) and \((k-1)^{k+1}/k^k\) otherwise. Choose \(\delta\) so the displayed row bound stays strictly below one.

There are now \(\eta,\epsilon>0,\ \rho<1\) uniform in the list and populations such that all these maps preserve the closed complex \(\eta\)-neighborhood \(J_\eta\) of \(J\), with absolute derivative row sums at most \(\rho\), for all \(y\in\mathcal U\). Here and below the thinnings can be held fixed during comparison. Indeed project the inputs to \(J\) and replace \(y\) by \(b\) from the definition of \(\mathcal U\). Products change by at most \(C\eta\) since word lengths are bounded, and the denominator changes by at most \(C(\eta+\epsilon)\) since the total absolute row perturbation is at most \(\epsilon\). Hence all scalar maps stay in fixed compact analytic neighborhoods, with denominators bounded away from zero. In (2) the change summed over occurrences is at most \(C(\eta+\epsilon)\), by separating the weight change from the changes of the bounded scalar factors. First choose \(\eta,\epsilon\) sufficiently small for the row gap. Then shrink \(\epsilon\) so the input displacement contributes at most \(\rho\eta\) to the output displacement and the weight change contributes at most \(C\epsilon<(1-\rho)\eta\). These comparisons use straight segments in convex neighborhoods. In particular
\[
 |\partial_{as} F_i|\le C |w_{ia}|,\qquad
 |D^2 F_i(z)[h,h]|\le C\sum_a |w_{ia}|\sum_s |h_{as}|^2.             \tag{3}
\]
For the second bound the inner sum of products has first derivative bounded by \(C\sum_a|w_{ia}|\sum_s |h_{as}|\), whose square has the required bound by Cauchy–Schwarz. Its second derivative satisfies the same quadratic bound directly. The outer scalar derivatives are uniformly bounded.

Identifying occurrences of equal colors gives a contraction on \(J_\eta^d\) for the unthinned system. Iteration from \(\phi(1)\) converges uniformly to the analytic fixed point \((\phi(r_i))_i\). Shrink the initial neighborhoods if needed so \(\psi(J_\eta)\) stays away from zero and \(1+\delta\).

## 2. Exact deletion and the cost of missing terms

Use \(N_i\) distinct copies of each color. A subset of content \(a\) has weight \(y_a a!/N^a\). The matching sum on these copies equals \(Z\) by expanding the exponential. After deleting \(b_i\) copies of each color, write \(Z_b\) for the remaining matching sum with unchanged weights. For \(b_i<N_i\), let \(P_i(b)=Z_{b+e_i}/Z_b\). In this section \(b\) denotes counts, independent of the real reference in §1.

With \(\beta=a-e_i\), set
\[
 \lambda_{ia}(b)=\frac{(N-b-e_i)_\beta}{N^\beta},\qquad
 c_{as}=b+e_i+\sum_{q<s}e_{j(a,q)} ,
\]
using falling factorials with value zero for insufficient counts. Splitting by the edge through a specified available vertex gives
\[
 P_i(b)^{-1}=1+\sum_a w_{ia}\lambda_{ia}(b)
                      \prod_s P_{j(a,s)}(c_{as}).                     \tag{4}
\]
A zero multiplier omits that term. Indeed, there are \((N-b-e_i)_\beta/\beta!\) choices, and for positive multiplier the product telescopes to \(Z_{b+a}/Z_{b+e_i}\). Each child has at most \(k\) more deletions than \(b\). Induct on the number of remaining vertices, starting from the empty matching sum \(1\). The thinned maps in §1 give a nonzero right side in (4) and potential in \(J_\eta\). Multiplying the right side by the nonzero \(Z_{b+e_i}\) gives \(Z_b\ne0\), justifying every ratio. Thus \(Z\) has a holomorphic logarithm on the convex domain.

For nonnegative integers \(h\) define
\[
 f_i(h)=\sum_a|w_{ia}|\min\!\left(1,(h+k)\sum_j(a_j-\mathbf 1_{j=i})/N_j\right).
\]
For \(|b|\le h\), this bounds \(\sum_a|w_{ia}|(1-\lambda_{ia}(b))\): sampling the word with replacement, each draw excludes at most \(h+k\) labels from its color on any previously successful prefix. In particular
\[
 0\le f_i(h)\le M+\epsilon,\qquad
 \sum_i N_i f_i(h)\le k(h+k)L(y).                                     \tag{5}
\]
For the second inequality interchange sums and use \(\sum_i a_i(a_j-\mathbf 1_{j=i})=(|a|-1)a_j\).

## 3. Two moment bounds

Put \(D_i(h)=\max_{|b|\le h,\ b_i<N_i}|\phi(P_i(b))-\phi(r_i)|\). The quantity stays uniformly bounded for every \(h\), since all messages have potentials in \(J_\eta\). Write
\[
 B_{ij}=\sum_a |w_{ia}|(a_j-\mathbf 1_{j=i}),\qquad
 \sum_i N_i B_{ij}\le k(M+\epsilon)N_j.                               \tag{6}
\]
In (4) replace the children of every impossible edge by their stationary values. Then restore all multipliers to one while holding the inputs fixed. The resulting output error in potential is at most \(C f_i(h)\), by interpolation in the multipliers through admissible thinnings. This separates missing-edge errors before linearizing.

For a history attaining the maximum in row \(i\), integrate the absolute first derivatives of this full map along the segment from stationary inputs to the filled children, grouping by child color. The resulting nonnegative matrix \(Q\), which may depend on \(h,y\), satisfies
\[
 D_i(h)\le C f_i(h)+\sum_j Q_{ij}D_j(h+k),\qquad Q\mathbf1\le\rho\mathbf1,\quad Q_{ij}\le C B_{ij}. \tag{7}
\]
Choosing a single maximizing history per row is important. A separate maximum of every entry need not retain the row gap.

Take any \(\rho<q<1\). Use Jensen on (7) with masses \(Q_{ij}/q\) at \(qD_j(h+k)\) and the remaining mass at the forcing term divided by that remaining mass. For \(p\ge2\),
\[
 D_i(h)^p\le C_p f_i(h)^p+q^{p-1}\sum_j Q_{ij}D_j(h+k)^p.
\]
By (5)–(6), \(U_p(h)=\sum_i N_iD_i(h)^p\) satisfies
\[
 U_p(h)\le C_p(h+k)L(y)+C k(M+\epsilon)q^{p-1}U_p(h+k).
\]
Choose one fixed \(p>2\) making the last coefficient less than one. Iterate indefinitely. The terminal term vanishes since \(U_p(h)\le C_p\sum_i N_i\) for each fixed instance, uniformly in \(h\). Summing the geometric series with linear forcing yields
\[
 U_p(h)\le C(h+k)L(y).                                                 \tag{8}
\]

Now Taylor expand the same full map at the stationary inputs. By (2)–(3),
\[
 D_i(h)\le C f_i(h)+\sum_j A_{ij}D_j(h+k)+C\sum_j B_{ij}D_j(h+k)^2,
\]
where \(s_i=|1-r_i+\delta|,\ \pi_i=N_i s_i\), and
\[
 A_{ij}=\frac{\sqrt{s_j}}{N_i\sqrt{s_i}}
          \sum_a a_i(a_j-\mathbf 1_{j=i}) |y_a r^a| .
\]
This uses the sum of the moduli at individual occurrences. The cancellation \(r_i r^{a-e_i}=r^a\) gives \(\pi_i A_{ij}=\pi_j A_{ji}\) exactly, even for complex \(y\). Thus \(A\mathbf1\le\rho\mathbf1\) gives \(\pi^\top A\le\rho\pi^\top\). Since \(\pi_i\) is uniformly comparable to \(N_i\), (6) gives \(\pi^\top B\le C\pi^\top\).

For \(W(h)=\sum_i\pi_iD_i(h)\) the Taylor inequality yields
\[
 W(h)\le C(h+k)L(y)+\rho W(h+k)+C\sum_i\pi_iD_i(h+k)^2.
\]
Use \(u^2\le \tau u+\tau^{2-p}u^p\) for \(u\ge0\), choosing \(\tau>0\) with \(\rho+C\tau<1\). By (8), the high-power term costs \(C_\tau(h+2k)L(y)\). The same geometric iteration now proves
\[
                 \sum_i N_i D_i(h)\le C(h+k)L(y).                     \tag{9}
\]
No simultaneous limit in populations and iteration depth is needed.

## 4. Mark one edge

Stationarity gives \(\partial_{r_i} S=0\), so \(D_v S=\sum_a v_a r^a\). In the matching sum, marking one edge of content \(a\) gives
\[
 \partial_{y_a}\log Z=\frac{(N)_a}{N^a}
                  \prod_{s=1}^{|a|}P_{j_s}\!\left(\sum_{q<s}e_{j_q}\right),
\]
where the word now has content \(a\). The expression is zero when infeasible. This identity needs no division by an activity. The multiplier differs from one by at most \(k\sum_j a_j/N_j\). For a feasible word, telescope the product against \(r^a\), using the uniform bounds on \(\psi,\psi'\) and the at most \(k\) prior deletions at each place. Hence
\[
 |D_v\Delta|\le C\left[L(v)+\sum_j N_j m_j(v)D_j(k)\right].
\]
Equation (9) proves the derivative bound in (1), also for impossible interactions. Integrate along \(s\mapsto sy,\ 0\le s\le1\), using \(m(y)\le M+\epsilon\) and \(\Delta(0)=0\), to obtain the value bound.

The derivative argument accommodates mixed edge sizes. Replacing it by a single uncovered-vertex count without weighting by edge size would generally give a different derivative.

## 5. Sharpness of the zero-free threshold

For \(k>1\) put \(M_c=k^k/(k-1)^{k+1}\). With any allowed bound \(M\ge M_c\), zeros of admissible \(Z(tx)\) approach \(t=1\). This rules out a common tube for the full class, including equality.

Take a disk \(D=\{|t-1|<\gamma\}\), \(0<\gamma<1\). In a rooted hypertree of depth \(n\), attach \(b\) edges to every nonleaf, each containing its parent and \(k\) new children, with all descendant subtrees disjoint. Give every vertex its own color of population one. Each edge has activity \(x=M_c/(b+1)\), so the maximum incident sum is at most \(M_c\). Choose \(b\) so \((1+\gamma/2)\lambda>M_c\), where \(\lambda=bx\). Write \(Z_n\) for the matching sum. The root deletion ratios satisfy
\[
 R_0=1,\qquad R_n=Z_{n-1}^{bk}/Z_n=(1+t\lambda R_{n-1}^k)^{-1}.
\]
Suppose \(Z_n\) is zero-free throughout \(D\) for every depth. Then the \(R_n,\ n\ge1\), are holomorphic on that disk and omit both zero and one, since \(t\lambda R_{n-1}^k\ne0\). Montel's two-omitted-values theorem gives normality in the spherical metric. For each real \(1-\gamma<t<1\) the iteration converges by §1 applied to one row of weight \(t\lambda<M_c\). Thus all subsequential meromorphic limits agree by the identity theorem, forcing convergence at \(t_*=1+\gamma/2\).

At \(t_*\) the real iterates lie in \([(1+t_*\lambda)^{-1},1]\), so convergence would be to the unique positive fixed point \(u\) of \(F(v)=(1+t_*\lambda v^k)^{-1}\). As \(t_*\lambda=(1-u)/u^{k+1}>M_c\), one has \(u<(k-1)/k\) and \(|F'(u)|=k(1-u)>1\). The initial value \(1\) differs from \(u\), and strict monotonicity prevents ever hitting it. Near \(u\) the mean-value theorem increases every nonzero distance from \(u\), a contradiction. Thus some finite depth has a zero in each such disk.

This argument only addresses uniformity over the entire class. It does not rule out stronger results for restricted populations or interaction patterns.
