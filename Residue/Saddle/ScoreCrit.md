# Quadratic insertion ratios with a dimension-free cubic error

Private internal derivation. All bounds concern exact arithmetic. The balanced-row proof below is elementary and independent of any asymptotic formula for the value. The second certificate specializes the deletion argument of [Theorem.md](Theorem.md), equations (6)–(7). [LocalCrit.md](LocalCrit.md), equation (G), identifies the proposed scalar correction as the signed second correction in that theorem.

## Result

Let \(T_h=\partial^N(z^h e^{c^\top z+z^\top Qz/2})(0)\), where \(N_i\ge1\) are integers, \(m=\min N_i\), \(c_i>0\), and \(Q\) is real symmetric. Suppose \(w>0\) satisfies
\[
 D=\operatorname{diag}(N),\quad W=\operatorname{diag}(w),\quad
 \Gamma=WQW,\qquad Wc+\Gamma\mathbf 1=N.
\]
Write \(G=(D+\Gamma)^{-1}\), \(g=\operatorname{diag}G\), \(u=\mathbf 1-Dg\), \(v=Gu\). On a matrix, \(\operatorname{diag}\) extracts the diagonal vector. Form the symmetric matrix
\[
 R_{ii}=N_i v_i+(u_i-3u_i^2)/2,\qquad
 R_{ij}=-u_i u_j/2-N_iN_jG_{ij}^2\quad(i\ne j).
\]
Put \(K=GRG\), \(p=2G\operatorname{diag}(K\Gamma)\), \(t=v+p\). Then the scores for \(T_h/(w^h T_0)\) are
\[
 A_i=1+t_i,\qquad A_{ij}=1+t_i+t_j-G_{ij}-2K_{ij}.                 \tag{1}
\]
The second formula includes \(i=j\). All scores together cost \(O(d^3)\) arithmetic and \(O(d^2)\) storage after solving the saddle. For small activities use \(u=\operatorname{diag}(G\Gamma)\) to avoid cancellation.

**Balanced-row certificate.** Suppose
\[
 \theta=\max_i N_i^{-1}\sum_j|\Gamma_{ij}|<1/2.
\]
Then \(T_0>0\), and for every mark of degree \(k=1,2\) simultaneously,
\[
 \left|\frac{T_h}{w^h T_0}-A_h\right|\le\frac{C_k}{m^3},\quad
 C_2=\frac{5\theta^2(3-2\theta)(1+\theta)(1-\theta)^4}{(1-2\theta)^8},
 \quad C_1=\theta(1-\theta)C_2.                                  \tag{2}
\]
The exact scaled ratio is at least \((1+\theta)^{-k}\prod_i (N_i)_{h_i}/N_i^{h_i}\), using falling factorials. Dividing the bound by this lower bound gives relative error for feasible marks. Return zero directly for an infeasible mark. For example, \(m\ge1000\) and \(\theta\le0.1\) give relative error below \(7.30\cdot10^{-10}\) on all pairs, including repeated ones. At \(\theta\le0.2\) the corresponding bound is \(2.20\cdot10^{-8}\). Constants deteriorate as \(\theta\uparrow1/2\).

**Input-row certificate.** Alternatively suppose
\[
 \alpha=\max_i\sum_j\frac{|Q_{ij}|N_j}{c_i c_j}\le s/(1+s)^2,
 \qquad 0\le s<1,\qquad q=1+s .
\]
Use the saddle branch \(r_i=c_iw_i/N_i\le q\) from zero interaction. Then
\[
 \left|\frac{T_h}{(N/c)^h T_0}-r^h A_h\right|\le\frac{B_k}{m^3},
 \quad B_2=\frac{5s^2(3+s)(1+2s)q^3}{(1-s)^8},\qquad
 B_1=\frac{s}{q^2}B_2.                                          \tag{3}
\]
At the smallest admissible \(s\), these constants are asymptotically sharp. The exact ratio in this scaling is at least \((1+s/q)^{-k}\prod_i (N_i)_{h_i}/N_i^{h_i}\). Either row test can succeed when the other fails.

The raw ratios have the extra factor \(w^h\) in (2) or \((N/c)^h\) in (3). Unscaled absolute \(O(m^{-3})\) fails in general, even at fixed dimension. These are estimates for scores. Multiplying by an approximate \(T_0\) adds the common value error, which can grow with dimension.

## Differentiating the proposed log

Use
\[
 L=\sum_i N_i\log(N_i/w_i)-\tfrac12\mathbf1^\top\Gamma\mathbf1
 -\tfrac12\log\det(I+D^{-1}\Gamma)+F,
\quad
 F=\sum_i\frac{u_i^2(4u_i-3)}{12N_i}-\tfrac12u^\top Gu
 -\tfrac13\sum_{i\ne j}N_iN_jG_{ij}^3 .
\]
The last sum is ordered. Write \(a=W\,dc\), \(H=W\,dQ\,W\), \(b=d\log w\), and use the Frobenius inner product. Differentiating balance gives
\[
 b=-G(a+H\mathbf1),\qquad d\Gamma=H+\operatorname{diag}(b)\Gamma+
 \Gamma\operatorname{diag}(b).
\]
Both row tests ensure \(\|D^{-1}\Gamma\|_\infty<1\), so the local differential exists. The leading differential is \(\mathbf1^\top a+\mathbf1^\top H\mathbf1/2\), as seen by rewriting the leading term as \(\sum N_i(\log(N_i/w_i)-1)+c^\top w+w^\top Qw/2\). The log determinant contributes \(-\langle G,H\rangle/2+v^\top(a+H\mathbf1)\) since \(\operatorname{diag}(G\Gamma)=u\). Finally
\[
 dF=\langle R,dG\rangle=-\langle K,d\Gamma\rangle
     =-\langle K,H\rangle+p^\top(a+H\mathbf1).
\]
Here \(du=-D\operatorname{diag}(dG)\) accounts for both the diagonal polynomial and the dependence of \(u^\top Gu\) on \(u\). Thus
\[
 dL=\sum_i w_i A_i\,dc_i+\tfrac12\sum_{ij}w_iw_j A_{ij}\,dQ_{ij}.
\]
The analogous differential of \(\log T_0\) has the true insertion ratios as coefficients, with the same half on the diagonal. This differentiates at independent \(c,Q\), allowing the saddle to move. It is unnecessary to form second derivatives of \(L\).

The formulas obey the exact Euler identities
\[
 c_iw_i A_i+\sum_j\Gamma_{ij} A_{ij}=N_i
\]
because \((D+\Gamma)t=u+2\operatorname{diag}(K\Gamma)\). These identities hold for the unmodified formulas, before any replacement of infeasible entries. At \(Q=0\) the repeated score is exactly \(1-1/N_i\).

## Direct proof in balanced coordinates

For a history \(0\le h\le N\), define \(U_i(h)=T_{h+e_i}/(w_iT_h)\), taking \(U_i=0\) for \(h_i=N_i\). Put \(X_i=U_i-1\), \(\gamma=D^{-1}\Gamma\), and let \((\mathcal L X)_i(h)=\sum_j\gamma_{ij}X_j(h+e_i)\). For a nonexhausted coordinate, coefficient differentiation of the exponential gives
\[
 U_i(h)=\frac{1-h_i/N_i}{1+(\mathcal L X)_i(h)},\qquad
 X_i(h)=-h_i/N_i-U_i(h)(\mathcal L X)_i(h).                     \tag{4}
\]
Indeed \((N_i-h_i)T_h=c_iT_{h+e_i}+\sum_j Q_{ij}T_{h+e_i+e_j}\). Starting from \(T_N=N!\), backward induction proves positivity of every feasible \(T_h\). The child bound \(|X_j|\le1\) puts the denominator in \([1-\theta,1+\theta]\), whence \(0\le U_i\le(1-\theta)^{-1}\le2\) and \(|X_i|\le1\). This also proves the stated ratio lower bound by telescoping. At exhaustion the second equality in (4) still holds with the child term set to zero.

### The first two homogeneous terms

All powers of vectors below are entrywise. Write \(a=Gh\), \(S=G\circ G\) with \(\circ\) the entrywise product, and set
\[
 \begin{split}
 z(h)&=v-a,\\
 J&=-2K-vv^\top+G\operatorname{diag}(v+g)-GDS,\\
 \xi(h)&=p+Jh+G\{Da^2-h\circ a\}.
 \end{split}                                                     \tag{5}
\]
They satisfy the polynomial identities, for all histories including formal children outside the box,
\[
 z=-D^{-1}h-\mathcal Lz,\qquad
 \xi=-\mathcal L\xi-z\circ\mathcal Lz.                            \tag{6}
\]
Under \((N,c,Q)\mapsto k(N,c,Q)\) at fixed \(h,w\), the terms scale as \(k^{-1}, k^{-2}\), respectively.

Here are details of the algebra. The first equation uses \((D+\Gamma)z=u-h\) and \(\operatorname{diag}(\Gamma G)=u\). For the second write \(B=D+\Gamma\), \(V=K+vv^\top/2\). Then
\[
 BV=\{\operatorname{diag}(Dv+\mathbf1-3u/2)-DSD\}G,\qquad
 \xi(e_i)-\xi(0)=-2Ve_i+v_iGe_i.
\]
The desired equation after multiplication by \(D\) reads
\[
 B\xi(h)+\bigg(\sum_j\Gamma_{ij}[\xi_j(h+e_i)-\xi_j(h)]\bigg)_i
 =D z(h)^2+h\circ z(h).
\]
The constant term on the left is \(Bp-2\operatorname{diag}(\Gamma V)+u\circ v=Dv^2\). The quadratic term is \(Da^2-h\circ a\). The linear term from the bracket alone is
\[
 2(Dg)\circ a-2DSDa-g\circ h+DSh-u\circ a ,
\]
by \(\Gamma G=I-DG\). Adding \(BJh\) gives \(-2D(v\circ a)+h\circ v\) as required. At zero history the single score is \(1+z_i(0)+\xi_i(0)\). Multiplying the two consecutive expansions through second order gives (1), since \(z_j(e_i)=v_j-G_{ij}\) and \(\xi_j(e_i)=p_j-2K_{ij}-v_i v_j+v_iG_{ij}\).

### A scalar polynomial bound

For \(0\le b<1\), \(n\ge0\), let \(\mathcal S_b f(n)=\sum_{j\ge0} b^j f(n+j)\), and denote a shift by \(f^+(n)=f(n+1)\). Define polynomials
\[
 a_b=\mathcal S_b n,\quad d_b=\mathcal S_b(b a_b a_b^+),\quad
 e_b=\mathcal S_b\{b(a_b d_b^++d_b a_b^+)\}.
\]
They solve the corresponding one-step recurrences \(P(n)=f(n)+bP(n+1)\). In particular
\[
 a_b(n)=\frac{n+b/(1-b)}{1-b},\quad
 d_b(n)=\frac b{(1-b)^3}\left[y^2+y+\frac b{(1-b)^2}\right],
 \quad y=n+\frac{2b}{1-b},\quad
 e_b(0)=\frac{5b^3(3+b)(1+2b)}{(1-b)^8}.                        \tag{7}
\]
The last evaluation follows by summing a cubic with \(\sum_j j^k b^j=(b\partial_b)^k(1-b)^{-1}\), \(0\le k\le3\).

Take \(\delta=1-\theta\), \(b=\theta/\delta\), \(n=|h|\), and abbreviate these polynomials by \(a_*,d_*,e_*\). Set \(E_1=X-z\), \(E_2=X-z-\xi\). Subtracting (6) from (4) gives
\[
 E_1=-U\circ\mathcal L E_1-X\circ\mathcal L z,\qquad
 E_2=-U\circ\mathcal L E_2-X\circ\mathcal L\xi-E_1\circ\mathcal L z .
\]
At exhaustion the terms multiplied by \(U_i=0\) vanish, and only formal children of the known polynomials occur. Therefore componentwise at depth \(n\)
\[
 |z|,|X|\le a_*(n)/m,\qquad
 |\xi|,|E_1|\le\delta d_*(n)/m^2,\qquad
 |E_2|\le\delta^2 e_*(n)/m^3.                                   \tag{8}
\]
For \(z,\xi\) iterate (6) indefinitely, since geometric decay times the polynomial growth in (5) kills the last term. For the others use backward induction, with \(|U_i|\theta\le b\) in the child errors and \(\theta=\delta b\) in the forcing terms. This proves (8) with the stated scalar recurrences.

For a pair, the omitted product beyond \(z_i(0)z_j(e_i)\) is \(X_i(0)E_{1,j}(e_i)+E_{1,i}(0)z_j(e_i)\). Thus one can use
\[
 C_1=\delta^2 e_*(0),\quad
 C_2=\delta\{e_*(0)+e_*(1)+a_*(0)d_*(1)+d_*(0)a_*(1)\}
     =\delta(1+b)e_*(0)/b.
\]
Here \(\delta^2\) was increased to \(\delta\) for the two individual errors. Substitution gives (2), using continuity at zero.

## Sharp comparison on input rows

Write \(H_{ij}=-Q_{ij}N_j/(c_ic_j)\). The fixed point \(r_i=1+r_i\sum_jH_{ij}r_j\) is unique on the sup-norm ball of radius \(q\) by the contraction factor \(2s/q<1\). Its coordinates are positive by the reciprocal form, and \(\|D^{-1}\Gamma\|_\infty\le\alpha q^2\le s\).

Normalize each legal draw at history \(h\) by \((N_i-h_i)/c_i\). Introducing a formal reciprocal population scale \(y\), the deletion recursion is
\[
 P_i(h;y)=\bigg(1-\sum_j H_{ij}\big(1-y(h_j+\delta_{ij})/N_j\big)
 P_j(h+e_i;y)\bigg)^{-1}.
\]
At \(y=1\), impossible choices have zero prefactor, and \(1/(1+s/q)\le P_i\le q\) by induction as above. The normalized marks are \(P_i(0;y)\) and \((1-y\delta_{ij}/N_j)P_i(0;y)P_j(e_i;y)\). At \(y=0\), \(P_i=r_i\). The Taylor terms through second order give \(r^h A_h\) at \(y=1\). Indeed \((1-yh_i/N_i)P_i(h;y)/r_i\) satisfies (4) with \(h_i/N_i\) replaced by \(yh_i/N_i\). Its first two coefficients solve (6), whose polynomial solutions are unique by \(\|D^{-1}\Gamma\|_\infty<1\).

For clarity on this formal expansion, expand all reciprocals geometrically in the entries of \(H\). Each term is a tree with a product of factors \(1-y\ell/N_j\), where \(\ell\) counts earlier deletions of the current color along the history. Order ancestors and earlier positions first. At \(y=1\) each prefix product is in \([0,1]\), since the first illegal draw has a zero factor. The remainder after degree two is bounded in modulus by the third elementary symmetric polynomial in the nonnegative \(\ell/N_j\). This follows by expanding from the right and stopping at the third selection, leaving an intact prefix. The tree weights in absolute value sum for each shape to at most the scalar weights with one type of row sum \(s/q^2\), by summing children first. Replacing each \(\ell/N_j\) by the full history depth divided by \(m\) then gives the one-type comparison. For fixed degree in \(y\), convergence follows from the geometric slack \(s/q^2<1/4\) in the scalar equation \(q=1+(s/q^2)q^2\), since the selected factors grow only polynomially in tree size. This also proves polynomial growth with history depth as needed for uniqueness.

In the scalar majorant put \(y=-m x\), so every selected coefficient is positive. Let \(1+Y_n=(1+nx)P(n;-mx)/q\) at depth \(n\) in this single type of size \(m\). The scalar equation is
\[
 Y_n=nx+s(1+Y_n)Y_{n+1}.
\]
The first three coefficients of \(Y_n\) are exactly \(a_s(n),d_s(n),e_s(n)\) of (7). The singleton and pair generating series are \(q(1+Y_0)\) and \(q^2(1+Y_0)(1+Y_1)\). Their cubic coefficients are \(q e_s(0)\) and \(q^3 e_s(0)/s\), proving (3).

For sharpness take one variable, \(N=m\), \(c=1\), \(Q=-s/(m q^2)\), \(w=mq\) and fixed \(0<s<1\). All tree weights are then nonnegative and all histories have a single color. As \(m\to\infty\) the prefix product before the third selection tends to one in every fixed tree. Dominated convergence by the summable cubic majorant shows that \(m^3\) times the absolute normalized errors tend to \(B_k\). The unscaled pair error is therefore asymptotic to \(B_2/m\), refuting a raw absolute cubic bound.

## Checks

[ScoreCrit.py](ScoreCrit.py) uses standard-library rational arithmetic. It checks (6) throughout five finite boxes, computes exact derivatives by the independent coefficient recurrence, tests singletons and all ordered pairs including exhaustion, checks the Euler constraints and both applicable bounds, and tests sharpness on a scalar sequence. The [recorded run](ScoreCrit.log) gives scalar error divided by its sharp bound increasing from 0.9333 at \(m=16\) to 0.99886 at \(m=1024\). This numerical check uses an equivalent tilt \(w=1\).
