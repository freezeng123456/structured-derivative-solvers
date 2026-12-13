# Local finite-multiplicity bounds for every coefficient gradient

Internal derivation, 13 December 2026. Uses the formal deletion identities (6)–(7) and the domain (4) of [Theorem.md](Theorem.md). The bounds certify truncation. They do not bound floating-point roundoff or establish priority.

## Two estimates

Use the notation of that theorem. Write \(H_0=\operatorname{diag}(N)\), \(P=(I-B)^{-1}\), \(M=P H_0^{-1}\), \(W_p=H_0^{-p}\), and
\[
 F_p=\tfrac12\operatorname{tr}\{W_p(P-I)\},\qquad
 U_p=P W_p M,\qquad \gamma=D(D-1)/2 .
\]
Matrices and series in this note are ordinary complex ones. All transposes are bilinear. In coefficientwise comparisons, \(P\succeq I\) means that every entry of \(P-I\) has nonnegative Taylor coefficients.

For every \(p\ge0\) and total activity degree \(h\ge1\),
\[
 [h]L_{p+1}\preceq
 \frac{\binom{1+(D-1)h}{2}^{p}}{(p+1)!}[h]F_p.                 \tag{A}
\]
Any desired marker of degree from 1 to \(D\) may be adjoined as an independent activity and evaluated at zero. Singletons enter the exponent as \(-x_{e_i} z_i/N_i\) for this purpose. For larger bounded marker degrees, enlarge \(D\) in the estimates. The active data and hence (4) remain unchanged.

Set \(y=R|x|\), \(\lambda=\log R\) and, for \(p\ge1\), put
\[
 Q_p=\frac{\gamma^p}{(p+1)!}\left(\frac{2p}{e\lambda}\right)^{2p}
 \le \frac1{p+1}\left(\frac{4\gamma p}{e\lambda^2}\right)^p .
\]
Then
\[
 \begin{split}
 |L_{p+1}(x)|&\le Q_p F_p(y)
   \le Q_p\frac{\eta}{2(1-\eta)}\sum_i N_i^{-p},\\
 |\partial_a L_{p+1}(x)|&\le R Q_p\,\partial_a F_p(y)
   \le R Q_p\frac{q^D\gamma}{(1-\eta)^2}
         \left(1+\frac{Ds}{1-\eta}\right)m^{-p-1}.
 \end{split}             \tag{B}
\]
Here \(\partial_a=\partial/\partial x_a\). One may drop one factor \((1-\eta)^{-1}\) from the last upper bound by using (D) below directly. Both bounds apply also to the respective errors after retaining \(S,L_1,\ldots,L_p\) at physical scale 1, by the formal signed remainder inequalities. They cover arbitrary complex phases. At \(p=0\) the sharper majorant is \(L_1\) itself.

## Proof by marking one possible collision

In a tree term of (7) contributing to degree \(h-1\) of \(\partial_a L_{p+1}\), the marker list and all geometric expansions supply at most \(1+(D-1)h\) draws. Write \(b_\ell\) for the number of earlier deletions of the color \(i_\ell\) at a draw. Each earlier deletion is a distinct earlier draw in that history, so \(T=\sum b_\ell\le\binom{1+(D-1)h}{2}\). With \(c_\ell=b_\ell/N_{i_\ell}\), the tree coefficient multiplies the elementary symmetric polynomial \(e_{p+1}(c)\). Jensen's inequality with weights \(b_\ell/T\) gives
\[
 e_{p+1}(c)\le\frac{(\sum c_\ell)^{p+1}}{(p+1)!}
 \le \frac{T^p}{(p+1)!}\sum_\ell b_\ell N_{i_\ell}^{-p-1}.    \tag{C}
\]
For \(T=0\) the left side vanishes. The last sum assigns a weight to a single collision pair. Keeping its color is the source of the local estimate.

Here is the exact generating series \(J_{a,p}\) for that last sum, with the original tree weights. Set \(v_i=N_i^{-p-1}\), \(c_{ib}=b_i x_b r^b/N_i\). For any ordered list \(A=(i_1,\ldots,i_t)\), write
\[
 f(A)=\sum_{u<w}(W_p M)_{i_u i_w},\qquad
 g_i=\sum_{b:b_i>0} c_{ib} f(i,\text{list of } b-e_i).
\]
Use the list order in the deletion formula. Then
\[
 J_{a,p}=r^a\{f(\text{list of }a)+a^\top P g\}.               \tag{D}
\]
To verify this, formally replace every deletion factor by \(1-z b_\ell v_{i_\ell}\) and take minus its derivative at zero. Let \(A_i(h')\) denote the resulting normalized derivative for a single incoming draw of color \(i\), with prior counts \(h'\). Normalize by the unperturbed value \(r_i\) and include that draw's own collision factor. Differentiating the reciprocal in (6) gives
\[
 A_i(h')=v_i h'_i+\sum_b c_{ib}
  \sum_{\ell\text{ in }b-e_i} A_{j_\ell}(h'+e_i+\sum_{u<\ell}e_{j_u}).
\]
The solution is \(A(h')=P\operatorname{diag}(v)h'+Pg\). Indeed the linear coefficient solves \(C=\operatorname{diag}(v)+BC\), and each prefix contributes \(C_{\rm later,earlier}=(W_p M)_{\rm earlier,later}\) since \(M\) is symmetric. The constant equation is therefore \(d=g+Bd\). Uniqueness follows recursively in activity degree. Apply the same rule to the marker list to get (D). For \(p>0\), reversing a pair can change its value. The root of each recursive list stays first.

The symmetric kernel \(U_p=P W_p M\) dominates \(W_p M\) entrywise in coefficientwise order. Symmetry follows from \(M=M^\top\) and \(P=M H_0\). Replace every pair kernel in (D) by \(U_p\), calling the new expressions \(\widetilde f,\widetilde g\). This gives precisely
\[
 \partial_a F_p=r^a\{\widetilde f(a)+a^\top P\widetilde g\}.   \tag{E}
\]
In fact \(dF_p=\tfrac12\operatorname{tr}(P W_p P\,dB)\), while
\(H_0 dB=\sum_b(bb^\top-\operatorname{diag}(b))\,d(x_b r^b)\).
The trace thus gives \(\sum_b\widetilde f(b)d(x_b r^b)\), and
\(d\log r=M\sum_b b r^b dx_b\) gives (E). Consequently \(J_{a,p}\preceq\partial_a F_p\). Combining (C) with (D)–(E) gives the derivative of (A) at degree \(h-1\) for every marker. Multiplication by \(x_a\), summation and division by \(h\) proves (A).

No positive-radius assumption in an absent marker is needed for these formal inequalities. Analytically one may shrink the radial dilation to any \(1<R'<R\) to gain strict slack in (4) before varying added markers, increasing \(\eta\) slightly if it was zero. The generating series in (B) are majorized by their nonnegative evaluations at \(y\). Since \(\binom{1+(D-1)h}{2}\le\gamma h^2\), maximize \(h^{2p} R^{-h}\) to get \(Q_p\), gaining the factor \(R\) for a derivative. At \(y\), \(P\) has row sums at most \(1/(1-\eta)\), \(P-I\) at most \(\eta/(1-\eta)\). Thus \(U_p\) has entries at most \(m^{-p-1}/(1-\eta)^2\). Each list has at most \(\gamma\) pairs and \(\sum_b c_{ib}\le s\), proving (B). Using (D) in place of (E) replaces the entry bound by \(m^{-p-1}/(1-\eta)\).

## Local and computable versions

Formula (D) or (E) charges only walks reached from the marker. For example, at \(y\), if \(\rho(i,j)\) is support-graph distance for \(B\), then \(P_{ij}\le\eta^{\rho(i,j)}/(1-\eta)\), with zero for unreachable vertices and unit numerator at distance zero. In (E),
\[
 (U_p)_{ij}=\sum_k P_{ik}P_{jk} N_k^{-p-1}.
\]
Thus a small population outside the marker component never enters, and a distant one is attenuated by two walks in the pair kernel. The term \(a^\top P\widetilde g\) first walks from a marker position to an interaction containing the pair. In particular only the scalar bound for the unmarked log needs a sum over all components.

### A sharper jet with exact low-degree zeros

For small fixed \(p\), avoid the worst-case radial maximization. Set
\[
 T_* =\sum_b (|b|-1)x_b\partial_b,\qquad
 C_p(t)=\frac{((t+1)/2)^p}{(p+1)!}\prod_{u=1}^p(t-u).
\]
Then coefficientwise
\[
 L_{p+1}\preceq C_p(T_*)F_p,\qquad
 \partial_a L_{p+1}\preceq C_p(T_*+|a|-1)J_{a,p}
 \preceq\partial_a\{C_p(T_*)F_p\}.                              \tag{F}
\]
Indeed, for a monomial \(x^\nu\), let \(t=\sum_b (|b|-1)\nu_b\). In any of its marked derivative trees there are exactly \(1+t\) draws, since the marker introduces all its positions and every other edge all but one. The first draw has zero collision count. For \(t>0\) the other \(t\) slots obey
\[
 e_{p+1}(c)\le\binom{t}{p+1}\left(\sum c_\ell/t\right)^{p+1}.
\]
This follows by maximizing at equal entries. Averaging any two entries preserves their sum and increases or preserves their product, so the elementary symmetric polynomial cannot decrease. Repeated averaging of the largest and smallest converges to equal entries. Applying the Jensen step of (C) and \(\sum b_\ell\le t(t+1)/2\) now gives the factor \(C_p(t)\). At \(t=0\) there are only singleton edges and all three comparison series have zero coefficient, regardless of the sign of \(C_p(0)\). For the derivative, include the marked edge in the degree count.

Evaluate (F) at \(|x|\). The final choice supplies all marker bounds by a single scalar reverse pass through a univariate jet of \(F_p((e^{z(|b|-1)} x_b)_b)\) through degree \(2p\) in \(z\). For \(p=2\) the scalar is \((T_*+1)^2(T_*-1)(T_*-2)F_2/24\). It automatically removes weighted degrees one and two. Differentiate with respect to the nonnegative evaluation arguments themselves, avoiding any derivative of the absolute-value function at zero. The log majorant vanishes at zero active input, while a marker derivative can remain nonzero.

A version with nonnegative jet coefficients avoids cancellation from the factors \(T_*-1,T_*-2\). Use activities \(x_b(z)=(1+z)^{|b|-1}|x_b|\). Write \(P(z),B(z)\) for evaluation there and
\[
 U(z)=\tfrac12\operatorname{tr}\{W_p P(z) [B(z)/(1+z)]\}
     =F_p(x(z))/(1+z).
\]
Build the divided \(B\) directly using powers \(|b|-2\), since singleton terms vanish in \(B\). All jet coefficients are nonnegative. Indeed the saddle iteration is positive, and the inverse coefficients obey \(P_j=P_0\sum_{k=1}^j B_k P_{j-k}\). A monomial of weight \(t\ge1\) carries the factor \((1+z)^{t-1}\) in \(U(z)\), so
\[
 C_p(T_*) F_p(|x|)=
 \left.\frac{((1+z)\partial_z+p+2)^p\partial_z^p U(z)}{2^p(p+1)!}\right|_{z=0}.
\]
In particular at \(p=2\) the required scalar is
\(
 [z^4]U+\tfrac94[z^3]U+\tfrac43[z^2]U
\).
The same nonnegative combination applies to its activity gradient. Numerical error from solving linear systems still requires control.

## One scalar and all ordinary gradients

Let \(T=e^{w_0}c^N Z_N(x)\) be the mixed derivative, with \(x_b=-w_b(N/c)^b\), and \(G_p=S+\sum_{j=1}^p(-1)^{j-1}L_j\). For \(2\le |a|\le D\),
\[
 \partial_{w_a}T=T(N/c)^a M_a(1),\qquad
 M_a(1)=-\partial_a\log Z_N.
\]
Use \(\widehat T=e^{w_0}c^N e^{G_p}\) and \(\widehat M_a=-\partial_a G_p\). For a linear coefficient \(c_i\), the exact and approximate normalized markers are
\[
 M_{e_i}(1)=1-\sum_b \frac{b_i x_b}{N_i}\partial_b\log Z_N,
 \qquad \widehat M_{e_i}=1-\sum_b \frac{b_i x_b}{N_i}\partial_b G_p .
\]
The coefficient derivative is \((N_i/c_i)T M_{e_i}(1)\). These formulas are the ordinary chain rule. Equivalently the singleton marker shifts \(c_i\) to \(c_i(1-x_{e_i}/N_i)\), and (7) deletes one vertex. The identity also holds order by order in inverse multiplicity. Indeed in the scaled problem the singleton changes the linear term by exactly the same factor independent of \(k\). The constant marker derivative is \(T\).

Any marker with \(a_i>N_i\) gives an exact zero and should be returned directly. Otherwise (7) and (6) give
\[
 |M_a(1)|\ge \Big(\frac{q}{q+s}\Big)^{|a|}
        \prod_i\frac{(N_i)_{a_i}}{N_i^{a_i}}
 \ge \Big(\frac{q}{e(q+s)}\Big)^{|a|}=:\ell_a .
\]
Indeed the reciprocal in (6) at each legal history has a perturbation of modulus at most \(s/q\), by induction on remaining vertices, so the ratio has modulus between \(q/(q+s)\) and \(q\). The list prefactors telescope to the falling-factorial fractions. Each fraction is smallest at \(N_i=a_i\) for \(a_i>0\). If log and normalized-marker error bounds are \(\epsilon,\delta_a\), respectively, then the relative gradient error is at most
\[
 (e^\epsilon-1)+e^\epsilon\,\delta_a/\ell_a .
\]
This uniform conversion remains valid for zero input activities. It separates the cost of relative accuracy in the common value from that of each local gradient ratio.

For clarity, a scalar formula adequate through \(G_2=S+L_1-L_2\) follows from (8) of Theorem.md. Use the indexed vectors \(b=e_i\) with weights \(d_b=N_i r_i\), and the interaction vectors with \(d_b=-x_b r^b\). Put \(u_b=b^\top M b\), \(t=\sum_b d_b u_b b\). Then
\[
 L_2=\frac18t^\top M t
   +\frac1{12}\sum_{b,c}d_b d_c(b^\top M c)^3
   -\frac18\sum_b d_b u_b^2 -\frac1{12}\sum_i N_i^{-1}.
\]
There are 9 single-cross pairings and 6 triple-cross pairings of two cubic factors. A quartic factor contributes 3 pairings. The last term subtracts the zero-activity normalization. Use \(L_1=-\log\det(I-B)/2\) with the branch from zero, or a continuously tracked determinant square root after exponentiation.

With \(n\) indexed vectors, a direct scalar evaluation after the saddle solve costs \(O(d^3+n^2D^2)\) arithmetic. Explicit zero markers must stay on the differentiation tape, or their first-order contributions must be supplied separately. Reverse the pair sum by streaming pairs and accumulating adjoints of \(M,d_b\), so storing a quadratic tape in \(n\) is optional. For the implicit saddle apply \(d\log r=M\sum_b b r^b dx_b\) to its accumulated adjoint. Thus a constant number of such passes suffices for all first derivatives of explicitly included activities. For all monomials in a dense degree range, a second option replaces the cubic pair sum by contracting the tensor \(\sum_b d_b b^{\otimes3}\) against itself with \(M\) along each mode. This costs \(O(nD^3+d^4)\) arithmetic and \(O(nD+d^3)\) storage including the tensor. The same orders hold in reverse mode. These counts concern arithmetic after the nonlinear solve and exclude input precision and rounding control.


## A nonnegative representation of the second correction

There is a way to evaluate \(L_2\) without subtracting the zero-activity term numerically. Put \(\lambda_b=x_b r^b\), and use the symmetric tensors
\[
 C=\sum_b\lambda_b\left.\nabla^3 u^b\right|_{u=\mathbf1},\qquad
 F=\sum_b\lambda_b\left.\nabla^4 u^b\right|_{u=\mathbf1}.
\]
These are falling factorials of the exponents, or equivalently sums over ordered distinct positions in a monomial. Define
\[
 h_i=(BP)_{ii}=N_i M_{ii}-1,\qquad
 g_i=\sum_{jk}C_{ijk}M_{jk}.
\]
Write \(M_i\) for row \(i\), \(F[M,M]=\sum_{ijkl}F_{ijkl}M_{ij}M_{kl}\), and \(\langle C,C\rangle_{M^{\otimes3}}=\sum_{ijklmn} C_{ijk}C_{lmn}M_{il}M_{jm}M_{kn}\). Then
\[
\begin{aligned}
 L_2={}&\tfrac18(2h+g)^\top M(2h+g)
       +\sum_i\frac{3h_i^2+4h_i^3}{12N_i}
       +\tfrac13\sum_{i\ne j} N_iN_j M_{ij}^3\\
      &+\tfrac13\sum_i N_i C[M_i,M_i,M_i]
       +\tfrac1{12}\langle C,C\rangle_{M^{\otimes3}}
       +\tfrac18 F[M,M].                                      \tag{G}
\end{aligned}
\]
Every term has nonnegative Taylor coefficients. Evaluate \(h_i\) as \((BP)_{ii}\) to avoid diagonal subtraction. For quadratic exponents the entire second line vanishes. For general degree one can form sparse \(C\) and contract \(F\) directly over ordered positions. At nonnegative activities the reverse pass has nonnegative partials through these expressions and the implicit saddle sensitivities. This argument does not certify a floating-point inverse or preclude cancellation for complex inputs.

### Derivation of (G)

Start from the formal Gaussian identity (8) of Theorem.md, with \(v=k^{-1/2}\). In the formal integral replace its scaled angle variables by
\[
 Y_i^{\rm old}=\frac{\log(1+i v Y_i)}{i v}.
\]
This is a valid formal substitution including its Jacobian. To see this without deforming any global contour, interpolate each coordinate by \(f_{i,\tau}(Y_i)=Y_i+\tau(Y_i^{\rm old}-Y_i)\). The derivative in \(\tau\) of the pulled-back density, including \(\prod_i f'_{i,\tau}\), equals the sum of its coordinate derivatives after multiplying by \(\partial_\tau f_{i,\tau}/f'_{i,\tau}\) in coordinate \(i\). Each is a Gaussian times a polynomial at any fixed power of \(v\), with zero integral by Gaussian integration by parts. This proves invariance coefficientwise.

Write \(D_j=\sum_i N_i e_i^{\otimes j}\), \(A=2D_3+C\). In the new variables the exponential terms use \((1+i vY)^b\), and the phase includes \(-v^{-2}\sum_i N_i\log(1+i vY_i)\). The linear terms cancel and the quadratic term has covariance \(M\). Including the logarithm of the Jacobian \(-\sum_i\log(1+i vY_i)\), the exponent beyond the Gaussian is
\[
 i v\left(\frac{A[Y,Y,Y]}6-\sum_iY_i\right)
 +v^2\left(\frac{(6D_4-F)[Y,Y,Y,Y]}{24}-\frac12\sum_iY_i^2\right)+O(v^3).
\]
The first term has zero mean. Thus \(L_2\) is half the expected square of the real polynomial multiplying \(iv\), less the expected coefficient of \(v^2\) and the zero-activity correction \(\sum_i(12N_i)^{-1}\). Pairing gives
\[
 \tfrac18(2h+g)^\top M(2h+g)
 +\tfrac1{12}\langle A,A\rangle_{M^{\otimes3}}
 -\tfrac34\sum_i N_i M_{ii}^2+\tfrac18 F[M,M]
 +\tfrac12\sum_i M_{ii}-\sum_i\frac1{12N_i}.
\]
After expanding \(A\), combine the diagonal \(D_3,D_3\) terms with the last diagonal terms using \(4(1+h)^3-9(1+h)^2+6(1+h)-1=3h^2+4h^3\). The result is (G).

## An all-order positive formula by centered Gamma moments

This is a second proof of (G) and gives separate dimension-free estimates that **do not require radial slack**. Only the two inequalities (4) at \(R=1\), with \(\eta<1\), are needed here. The formula is a formal moment identity. It requires no integration of an exponential of a positive high-degree polynomial.

Write \(H_0=\operatorname{diag}(N)\), \(V=H_0^{-1}\), \(\lambda_b=x_b r^b\). Introduce symmetric tensors
\[
 T_j=\sum_b\lambda_b\left.\nabla^j u^b\right|_{u=\mathbf1},\qquad
 R_j=(j-1)!\sum_i N_i e_i^{\otimes j}.
\]
In particular \(A=T_2=H_0 B\) and \(M=(H_0-A)^{-1}\). For a pair of fields \((Y,Z)\), let \(\mathcal W\) mean formal Gaussian pairings with the symmetric matrix
\[
 \mathcal K=\begin{pmatrix}
 M&M\\ M&M-V
 \end{pmatrix}.
\]
This matrix need not be positive semidefinite. The Gaussian notation means contraction of a polynomial and supplies no real sampling interpretation. Then, for \(p\ge1\),
\[
 L_{p+1}=[v^{2p}]\log\mathcal W\exp\left(
  \sum_{j\ge3}\frac{v^{j-2}}{j!}
           \big\{T_j[Y^{\otimes j}]+R_j[Z^{\otimes j}]\big\}\right).   \tag{H}
\]
Each coefficient is a finite sum over **connected** pairings with nonnegative Taylor coefficients in \(x\). At positive activities compute \(M-V=B M\). Taking a scalar log by series arithmetic can lose the benefit of positivity. One can enumerate connected pairings directly.

### Centering and formal cumulants

In the original coefficient extraction replace \(z_i\) by \(r_i z_i\), and put \(\xi_i=z_i/(kN_i)-1\). Define the normalized product functional
\[
 \mathcal E_k f=(kN)![z^{kN}]\,e^{\sum z_i} f(\xi).
\]
The constant and linear terms in the exponent give exactly
\[
 Z_{kN}(kx)e^{-kS}=\mathcal E_k\exp\left(
 -k\sum_{j\ge2}T_j[\xi^{\otimes j}]/j!\right).
\]
Indeed the linear terms in \(\xi\) cancel by \(N_i(r_i-1)=\sum_b b_i\lambda_b\), and the coefficient change contributes \(r^{-kN}\). Each coordinate has moments
\[
 \mathcal E_k(1+\xi_i)^m=\prod_{a=0}^{m-1}(1-a/(kN_i)).
\]
Set \(u=-1/k\) formally. A coefficient in the activities is a Laurent polynomial in \(u\), so the substitution is justified by all positive integer scalings. These are then the moments of a Gamma variable of shape \(N_i/u\) and scale \(u/N_i\), centered by subtracting one for \(\xi_i\). More directly the one-coordinate formal log moment generating series is
\[
 -t-(N_i/u)\log(1-u t/N_i)
    =\sum_{j\ge2}(j-1)!(u/N_i)^{j-1}t^j/j!.
\]
Thus cumulants vanish in degree one, and a degree-\(j\) cumulant imposes equality of all its colors and has weight \((j-1)! (u/N_i)^{j-1}\).

### Graph reduction

Expand the formal exponential. Each left vertex is an interaction with tensor \(T_j/u\), and each right vertex is a cumulant block. Match the ordered left slots to the slots in these blocks. The factorials are exactly those from the exponential, symmetric tensors and unordered cumulant blocks. More explicitly for \(l,r\) labeled left and right vertices and fixed ordered degree lists, divide the sum over bijections of slots by \(l!r!\prod_v d_v!\), then sum over degree lists. Thus each bipartite multigraph has reciprocal automorphism weight, counting parallel-edge permutations and preserving the two types. The logarithm selects connected graphs, because the weights factor over components and summing unordered collections of components exponentiates the connected sum. With \(e\) edges and \(n\) vertices, the power of \(u\) is \(e-n\). Every degree is at least two. The substitution \(u=-1/k\) makes the left side of the log identity \(\sum_{j\ge1}u^{j-1} L_j\).

For excess zero a connected graph is an alternating cycle, giving \(\frac12\sum_{j\ge1}\operatorname{tr}(B^j)/j=L_1\). This includes the two-parallel-edge cycle. For positive excess, suppress every maximal chain of degree-two internal vertices. The residual multigraph is connected, allows loops, and has minimum degree three. A degree-two right vertex contributes \(V\), a degree-two left vertex contributes \(A\). Summing a chain according to its endpoint types gives
\[
 LL:\ V+VAV+\cdots=M,\qquad
 LR:\ I+VA+\cdots=P,\qquad
 RR:\ A+AVA+\cdots=AP.
\]
For \(RL\) transpose the \(LR\) sum. These geometric sums are formal because every additional pair of nodes contains an interaction. Rescale each surviving right tensor from \((j-1)!\sum_i N_i^{1-j}e_i^{\otimes j}\) to \(R_j\), putting one \(V\) at the corresponding end of each incident edge. This changes \(LR\) to \(PV=M\) and \(RR\) to \(VAPV=M-V\).

To see that the chain reduction preserves weights, label the surviving vertices and their slots. A choice of matching among slots and one allowed chain length per matched pair reconstructs the expanded graph uniquely up to relabeling its degree-two vertices. The automorphism fixing all surviving slots is trivial, since it fixes each chain from a specified end. Dividing by surviving vertex and slot permutations thus recovers the correct factors, including loop reversals. Conversely every connected graph of positive excess has a surviving vertex and is obtained in this way. Suppression preserves \(e-n\), and the remaining vertices satisfy \(\sum(d_v-2)=2p\). The connected Gaussian pairing rule now gives (H), with at most \(2p\) vertices and \(3p\) edges. For \(p=1\) the possibilities are one quartic vertex or two cubic vertices. Contracting them yields (G). For example the right quartic gives \(3\sum h_i^2/(4N_i)\), while the right-right single-cross term replaces \(M\) by \(M-V\) in the \(h\)-square and subtracts \(\sum h_i^2/(2N_i)\).

## Explicit bounds with no radial margin

Assume (4) at \(R=1\). Define
\[
 c_j=(j-1)!\left(1+\binom{D-1}{j-1}\right),\quad
 C=\max_{j\ge3} c_j/j!,\qquad
 K=6(1+2C)^2/(1-\eta)^3.
\]
For \(p\ge1\) the graph formula implies
\[
 \begin{aligned}
 |L_{p+1}(x)|&\le(Kp)^p\sum_i N_i^{-p},\\
 |\partial_a L_{p+1}(x)|&\le (Kp)^p m^{-p-1}\,
 p q^D\left(1+\frac{sD}{1-\eta}\right)
       \left(2D+\frac{3D(D-1)}{1-\eta}\right).                 \tag{I}
 \end{aligned}
\]
The outer factor \(p\) can be absorbed by replacing \(K\) with \(2K\). The stronger walk bounds (D)–(F) remain available at the actual arguments. Indeed the implicit function and resolvent are analytic near \(|x|\) because the fixed-point map has row contraction at most \((s+\eta)/q<1\), and \(P\) has row norm at most \((1-\eta)^{-1}\). The finitely many jets in (F) are therefore well defined. If signed log truncation errors at the boundary are needed, take the radial limit from below. The finite-population deletion ratios stay bounded away from zero.

### Proof

Take positive majorants at \(|x|\). For any vertex of degree \(j\ge3\), fixing one slot to color \(i\) and summing the others costs at most \(N_i c_j\), **including the sum over its two types**. The right vertex contributes \((j-1)!N_i\). For the left vertex sum \(\lambda_b b_i(|b|-1)_{j-1}\) and use \(\sum_b b_i\lambda_b\le sN_i\). All propagators are bounded entrywise by \(M_{ij}=P_{ij}/N_j\).

Fix a connected pairing of excess \(p\) and choose a spanning tree. There are \(p+1\) remaining edges, including all loops. Choose one endpoint per such edge and use \(M_{ij}\le 1/((1-\eta)N_i)\) there, by symmetry. The product of the \(p+1\) inverse populations is at most the average of their \((p+1)\)-st powers. For each term root the tree at the charged endpoint. Every nonroot vertex sends its parent at most its own factor \(c_j\) times \(1/(1-\eta)\) and its children's factors, by \(\sum_j M_{ij}N_j\le 1/(1-\eta)\). At the root the charged slot instead gives \(\sum_i N_i N_i^{-p-1}=\sum_i N_i^{-p}\). Thus the total contraction costs at most
\[
 (1-\eta)^{-3p}\prod_v c_{d_v}\sum_i N_i^{-p}.
\]
This argument is valid also for the one-vertex tree.

For \(n\) surviving vertices, the number of ordered degree lists with \(\sum(d_v-2)=2p\) is \(\binom{2p-1}{n-1}\), and the number of pairings, including disconnected ones for this count only, is \((2(p+n)-1)!!\). After factorials, the numerical sum is bounded by
\[
 \sum_{n=1}^{2p}\binom{2p-1}{n-1}\frac{C^n}{n!}(2(p+n)-1)!!
 \le(6p)^p(1+2C)^{2p},
\]
using \((2l-1)!!\le2^l l!\) and \((p+n)!/n!\le(3p)^p\). This proves the first inequality.

For a direct derivative in \(\lambda_a\), a marked left vertex of degree \(j\) has total mass at most \((D)_j\le D c_j\). Alternatively differentiating any propagator inserts a degree-two vertex of total mass at most \(D(D-1)\) by \(dM=M\,dA\,M\). Root the tree at the marked vertex. Bound every remaining edge outside the tree by \(m^{-1}/(1-\eta)\) without charging any root color. There are still \(p+1\) such edges. There are at most \(2p\) vertex choices or \(3p\) edge choices, with one extra propagator in the latter case. This supplies the factors in the final parentheses of (I). Finally
\[
 \frac{\partial\lambda_b}{\partial x_a}
   =r^a(\delta_{ab}+\lambda_b b^\top M a),\qquad
 \sum_b \lambda_b b^\top M a\le sD/(1-\eta).
\]
The chain rule proves the second bound. The same proof includes an absent singleton through its induced change in the saddle.

## Independent finite check

The [local check](local_crit_check.py) uses exact fractions and the direct scaled factorial log to test (A), (D)–(F), the singleton chain, both formulas for the second correction and the feasible-marker lower bounds. The [run](local_crit_check.log) includes unequal populations, impossible edges, a zero-activity mixed marker and both list orientations. It is a finite algebra check, separate from the proof.

A [second check](gamma_crit_check.py) tests (H) independently. It prescribes \(\lambda_b=t w_b\), so \(r_i=1+t\sum_b b_i w_b/N_i\) and the factorial series is evaluated at \(x_b=t w_b/r^b\). The other calculation evaluates Wick pairings in the two-field formula and takes the formal log. The [recorded run](gamma_crit_check.log) agreed for \(L_1,\ldots,L_4\) through \(t^6\), including a mixed quartic interaction and populations \((1,3)\).
