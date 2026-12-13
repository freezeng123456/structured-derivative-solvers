# Audit of stationary factors in the matrix solver

Private internal review, 13 December 2026. The score radii in matrix/diffuse.py are valid for the stated symmetric inputs. They even admit a common improvement by \(q^{-2}\). The dangerous case for a naive division of an absolute error bound is \(y^a<1\), as occurs with positive interactions. Division by a real \(y^a\ge1\) only shrinks the error. The argument below avoids a lower bound on \(y^a\). The frozen solvers and data were left unchanged.

## A proof using the deletion recurrence

Use the notation of matrix/Method.md except \(W=-A\). The counts \(M_i\) are grouped, \(\alpha=\max_i\sum_j|W_{ij}|M_j<1/4\), \(\beta=\max|W_{ij}|\), \(q=1+\alpha q^2\) on the smaller branch. Write \(x=-1/k\) for counts multiplied by \(k\) and interactions divided by \(k\). For a deletion history \(g\), set \(a_{ij}=(g_j+\mathbf1_{i=j})/M_j\). Let
\[
 P_i(g)=\frac1{1-\sum_j W_{ij}M_j(1+a_{ij}x)P_j(g+e_i)},\qquad
 y_i=P_i(g)|_{x=0},\qquad S_i(g)=\frac{P_i(g)/y_i-1}{x}.
\]
The series are formal in \(W\), with polynomial coefficients in \(x\) at each activity degree, even for impossible histories. A draw \((g,i)\) is feasible if \(g+e_i\le M\). At \(x=-1\) feasible draws give \(P_i(g)=H_{M-g-e_i}/H_{M-g}\) by the matching recurrence. Subtracting the stationary denominator gives
\[
 S_i(g)=P_i(g)\sum_j W_{ij}M_jy_j
       \big[a_{ij}+(1+a_{ij}x)S_j(g+e_i)\big].                    \tag{1}
\]
Consequently all \(x\)-coefficients of \(P_i,S_i\) are nonnegative formal activity series for **every** history, by induction on activity degree.

For \(F=\sum F_jx^j\) define the signed remainder
\[
 R_p(F)=(-1)^p\left(F(-1)-\sum_{j<p}(-1)^j F_j\right),\quad p\ge0.
\]
If all coefficients and remainders are nonnegative then \(0\le R_p(F)\le F_p\), since \(R_p+R_{p+1}=F_p\). This property passes to sums, coefficientwise finite geometric sums and products by
\[
 R_p(FG)=R_p(F)G(-1)+\sum_{j<p}F_j R_{p-j}(G).
\]
For a feasible parent \(0\le a_{ij}\le1\). If \(a_{ij}<1\), the child is feasible and \(1+a_{ij}x\) has the property. If \(a_{ij}=1\), the child may be exhausted, but
\[
 R_0((1+x)F)=0,\qquad R_p((1+x)F)=F_{p-1}\quad(p\ge1).
\]
Thus no sign information on an illegal child's remainders is needed. Inducting on remaining population, first use the geometric series for \(P_i\), then (1) for \(S_i\). This proves the property for both at feasible draws, including the last vertex.

A bare singleton divided by its stationary value equals \(1+x S_i(0)\). A feasible bare pair divided by \(y_i y_j\) is
\[
 B=(1+xS_i(0))(1+xS_j(e_i)).
\]
Do not assume that the normalized individual factors have nonnegative \(R_0\) as formal activity series. Instead, for \(p\ge2\),
\[
 R_p(B)=R_{p-1}(S_i+S_j)+R_{p-2}(S_iS_j),
 \qquad 0\le R_p(B)\le [x^p]B.                                  \tag{2}
\]
The singleton version uses just \(R_{p-1}(S_i)\). The inequalities are coefficientwise in \(W\), so taking moduli controls arbitrary signs.

To bound the right hand side let
\[
 U_l=\frac1{1-(\alpha+(l+1)t)U_{l+1}},\qquad V_l=(U_l/q-1)/t,
 \qquad f_p=[t^p]U_0,\quad h_p=[t^p]U_0U_1.
\]
These are the scalar series of DiffuseCrit.md. At depth \(l=|g|\), the ordinary row sum costs \(\alpha\) and the row weighted by \(a_{ij}\) costs at most \((l+1)\beta\). Thus \(P_i\) is majorized by \(U_l(\beta x)\), and (1) gives \(S_i\preceq\beta V_l(\beta x)\) because
\[
 V_l=U_l q\big[(l+1)+(\alpha+(l+1)t)V_{l+1}\big].
\]
Here comparison is coefficientwise after taking absolute activities. One can insert a radial variable multiplying \(W,\alpha,\beta\) and compare degree by degree. At fixed selection order \(p\), a tree of \(m\) edges incurs at most polynomial growth in \(m\) from the selections and depths. The Catalan sum still converges for \(\alpha<1/4\), with \(\alpha=0\) immediate. In particular (2) requires no convergence of the infinite series in \(x\) at \(-1\).

The absolute errors after degree \(p-1\), for both \(p=2,3\), are therefore bounded by
\[
 \text{single}\ \le\ \beta^p f_p/q\ \le\ \beta^p h_p/q^2,\qquad
 \text{pair}\ \le\ \beta^p h_p/q^2 .
\]
The middle inequality uses \([t^0]U_1=q\). Lines 66 and 71 use the larger bound \(\beta^p h_p\) with the correct polynomials. This argument independently justifies the placement of the radius inside the parentheses in lines 83 and 96.

## Coefficients and grouping

For symmetric \(A\), equal rows imply equal columns. With variables \(c_i z_i\) summed within each group, differentiation gives
\(T_b=c^{N-b}(N)_b H_{M-a}\) with original falling factorials and grouped deletions \(a\). This identity is evaluated at each mark. Differentiating a constrained grouped parameterization would instead combine several derivatives.

Write \(\Gamma_{ij}=M_iM_j y_i y_j A_{ij}\), \(D=\operatorname{diag} M\). Lines 49–53 have \(H=D^{-1}\Gamma\) and \(G=(I+H)^{-1}D^{-1}\), equal to \((D+\Gamma)^{-1}\). The leading value and determinant have the signs of DiffuseCrit.md. Substituting \(G-D^{-1}\) for its kernel gives \(F=-L_2\). Line 60 counts each ordered off-diagonal pair twice via the lower triangle. Omitting \(F\) costs \(n\kappa^2(3/4+5\lambda/6)\) from the quartic and two cubic graphs, where \(\kappa=\beta q^2/(1-s)\), \(\lambda=s/(1-s)\), \(s=q-1\). This is line 57. Line 61 is the \(L_3\) bound.

To check score coefficients, vary the grouped linear and quadratic parameters independently at the evaluation point. The leading stationary term gives normalized score one. The determinant differential is \(-\langle G,d\Gamma\rangle/2\). The \(F\) differential is \(\langle R,dG\rangle=-\langle GRG,d\Gamma\rangle\), with \(R\) as in lines 73–74. Indeed \(du_i=-M_i\,dG_{ii}\) gives the diagonal entries, and the ordered cubic sum gives \(-M_iM_jG_{ij}^2\) off diagonal. The saddle variation in ScoreCrit.md gives \(v=G u\), \(K=GRG\), \(p=2G\operatorname{diag}(K\Gamma)\). Line 77 stores the intermediate vector before multiplication by \(G\), which line 78 completes. These are formal coefficients by differentiating the activity identity termwise, without differentiating an error inequality.

With \(u_*=1/k=-x\), the single score through second order is \(1+u_*v_i+u_*^2p_i\). The pair **including** its group falling factor has coefficients \(1,v_i+v_j-G_{ij},p_i+p_j-2K_{ij}\). Set \(\Delta=\mathbf1_{i=j}/M_i\) for group indices. Formal division by \(1-u_*\Delta\) gives the bare coefficients
\[
 1,\quad \ell=v_i+v_j-G_{ij}+\Delta,\quad p_i+p_j-2K_{ij}+\Delta\ell .
\]
This proves lines 92–96 for both orders. Distinct original coordinates in one group require \(\Delta\) but no individual falling correction. A repeated original coordinate \(r\) contributes \(1-1/N_r\) in line 98. If \(N_r=1\) line 89 returns the exact zero sentinel before any logarithm. Diagonal monomial gradients are twice diagonal matrix-entry gradients.

## Precision and a validation gap

For \(\alpha<1/8\) the box of radius \(1/4\) about one has denominator at least \(27/32\) and contraction constant below \(128/729\). The checked residual times two encloses the stationary solution. The Newton path and discarded iterate radii need no accuracy assumption. Arb upper endpoints are exact dyadics and its radius constructor rounds outward. Using upper input loads in the positive scalar series preserves the bounds. The value and score errors are added as independent intervals, and lines 100–101 reject nonfinite or wide final results. The working precision is a heuristic with rejection. It does not guarantee success on all inputs.

For the frozen test domain the real-arithmetic truncation gates have slack. Since \(n\beta\le1/32\), \(q\le26/25\), \(1-s\ge24/25\), the log and score third-order constants are below 5 and 256 respectively. Hence \(5n\beta^3\) and \(256\beta^3\) are both below \(2^{-11}/n^2\) for \(n\ge2^{82}\). The prescribed tolerance \(2^{-b-9}\) is at least this large. This argument concerns the analytic gates only.

**Input validation outside the contract.** Lines 21–24 check symmetry after compression. With \(N=(2,2)\), \(c=(1,1)\), \(Q=((0,t),(0,t))\), \(t=1/128\), the identical rows compress to zero. The solver returns 0 as the log value, whereas the quadratic using the symmetric part gives \(\log(1+3t+t^2/2)\). The input violates symmetry. Short rows can also evade the compressed check. The frozen race validates the full matrix first. For a standalone release insert the following before grouping.

~~~python
rows = case["matrix"]
d = len(n)
if len(c) != d or len(rows) != d or any(len(row) != d for row in rows):
    raise ValueError("dimension")
if any(Fraction(*rows[i][j]) != Fraction(*rows[j][i])
       for i in range(d) for j in range(i)):
    raise ValueError("symmetry")
~~~

As a defensive implementation detail, reject a nonfinite residual component before taking a Python maximum. A NaN in a later position need not win the comparison. No such failure was observed. The independent check below verifies the exact residual against the returned bound on all nine original cases.

## Reproducible checks

[Check script](marker_audit.py) · [Recorded run](marker_audit.log). Run with python-flint 0.9.0 and bytecode disabled. Both manifests verified. At the returned Newton midpoint, rational arithmetic verified the uncompressed residual bound, the input norm bounds and the grouping for all nine cases. Five used first-order scores and four used second order. No timing or replacement trials were run.

Separate exact derivative checks covered a mixed-sign five-variable partially grouped input, both flat signs at load \(512/4097\), and zero interaction. All 120 nonzero log intervals contained the high-precision evaluation of the exact rational derivative's logarithm. All 13 infeasible insertions returned the zero sentinel. The normalized scores were checked separately from their common log-value uncertainty. The largest upper estimate for score error divided by its radius was 0.999734. The final check reproduces the malformed-input gap.
