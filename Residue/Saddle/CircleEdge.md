# The sharp gap scale for complex quadratic coefficients

Private internal derivation, 13 December 2026. This is an extension of [CircleAudit.md](CircleAudit.md). It uses only the fixed-gap case there, including its small-field tilt, and elementary Gaussian and analytic estimates. The issue is that the crude absolute bound on the outer circle loses \(\exp(O(\sqrt n))\), while a single application of Schwarz loses a further power of the gap. We eliminate both losses.

## Result

In the notation of that note, keep \(\beta\) fixed but allow \(\delta=1-\|H\|_2>0\) to shrink. There exist \(C,c,D_*>0\) depending only on \(\beta\) such that, for \(D_*=D_*(\beta)\le L=n\delta^3\), \(|t|\le1\) and \(1\le p\le cL\),
\[
 T(t)\ne0,\qquad
 \left|F(t)-\sum_{k=0}^{p-1}A_k(t)\right|
 +\left|\log F(t)-\sum_{k=1}^{p-1}L_k(t)\right|
 \le (Cp/L)^p.                                                     \tag{1}
\]
Thus the leading determinant equivalent holds uniformly even with a shrinking gap provided \(n\delta^3\to\infty\). This scale cannot be improved for an equivalent in general. Section 7 gives exact zeros at gap of order \(n^{-1/3}\) already for real negative semidefinite matrices of rank seven, showing sharpness in order for nonvanishing as well.

We first prove a uniform bound on \(F\) when \(n\delta^3\ge1\). All unspecified constants below may depend on \(\beta\). We absorb \(t\) into \(H\) during this step. Write
\[
 f(z)=\prod_i(1+z_i/\sqrt{N_i})^{N_i}e^{-\sqrt{N_i}z_i},\qquad
 H=AA^T+BB^T
\]
by splitting the Takagi factor at singular value \(1/16\). Columns of \(A\) correspond to values above that threshold. Then \(A^*B=0\), \(B^*B=\Sigma\) diagonal, \(\|B\|^2\le1/16\), and \(A\) has \(m\le256\beta^2\) columns. With independent real standard normals \(\xi,G\),
\[
 T=\mathbb E f(A\xi+BG).
\]
The bound \(\|H_{i:}\|^2\le\beta^2 N_i/n\) implies \(\|A_{i:}\|\le 4\beta \sqrt{N_i/n}\). Consequently \(BB^T\) satisfies the entry bound with constant \(\beta+16\beta^2\).

## 1. Integrating the low singular values

For complex \(\|\xi\|\le 2a\sqrt n\) with \(a>0\) a sufficiently small constant, \(v=A\xi\) satisfies \(\|D^{-1/2}v\|_\infty\le8a\beta\). Apply the fixed-gap field tilt of CircleAudit, equations (7)–(8), with \(b=0,\ \eta=D^{-1/2}v\), covariance \(BB^T\) in the normalized variables, and parameter 1. Equivalently set
\[
 z=v+Bu,\qquad u=B^T\nabla\log f(z),\qquad \mu=D^{-1/2}z.
\]
These equations have the small analytic solution with \(\|\mu\|_\infty\le1/8\) by that contraction. Include the factor \(\exp(-\sum_i\sqrt{N_i}v_i)\) from the translated \(f\). The exact identity is
\[
 e^{-\xi^T\xi/2}\mathbb E_G f(v+BG)
 =e^{\Psi(\xi)}R(\xi),\qquad
 \Psi=\log f(z)-u^Tu/2-\xi^T\xi/2.                                \tag{2}
\]
Here \(R\) is the original normalized Gaussian expectation \(T\) with covariance
\(\operatorname{diag}((1+\mu)^{-1})BB^T\operatorname{diag}((1+\mu)^{-1})\). It is analytic on the indicated complex ball and uniformly bounded. Indeed that covariance \(J\) has norm below \(1/8\) and fixed entry constant. The fixed-gap theorem bounds \(\det(I+J)^{1/2}R\). Also \(|\operatorname{tr} J|\) and \(\|J\|_F\) are bounded, so the trace-log series gives \(|\log\det(I+J)|=O(1)\), using \(|\operatorname{tr}J^s|\le\|J\|_F^2\|J\|^{s-2}\) for \(s\ge2\). When \(m=0\) this already proves the desired uniform bound.

The saddle action is analytic and \(O(n)\) on the complex ball since \(\|u\|\le C\sqrt n\) and \(\|\mu\|_\infty\le1/8\). Linearizing gives \(z=(I+BB^T)^{-1}A\xi+O(\|\xi\|^2)\) at zero. Thus
\[
 \Psi(\xi)=-\tfrac12\xi^TP\xi+W(\xi),\qquad
 P=I+A^T(I+BB^T)^{-1}A.
\]
The zero of \(W\) has order at least three. By Cauchy estimates on the smaller ball \(\|\xi\|\le a\sqrt n\),
\[
 \|\partial^j W\|\le C_j n^{-1/2}\|\xi\|^{3-j}\ (0\le j\le2),\quad
 \|\partial^j W\|\le C_j n^{1-j/2}\ (j\ge3),\qquad
 \|\partial^j R\|\le C_j n^{-j/2}.                                  \tag{3}
\]
All these derivatives are in at most \(256\beta^2\) coordinates.

## 2. An exact real-part estimate

For \(s_i=|1+\mu_i|^2\) and \(\psi(s)=s-1-\log s\),
\[
 2\Re\log f(z)=\|z\|^2-\sum_i N_i\psi(s_i).
\]
The defect \(r=\nabla\log f(z)-\bar z\) has entries \(\sqrt{N_i}(1-s_i)/(1+\mu_i)\). On \(3/4\le s_i\le4/3\), \(\psi(s_i)\ge9(s_i-1)^2/32\), so \(\|r\|^2\le5\sum_iN_i\psi(s_i)\). By orthogonality,
\[
 u=\Sigma\bar u+B^Tr,\qquad
 \|Bu\|^2-\Re u^Tu\le(\Im u)^T(I+\Sigma)\Im u\le\|B\|^2\|r\|^2.
\]
The last inequality follows by taking imaginary parts and using \((I+\Sigma)^{-1}\preceq I\). Because \(5\|B\|^2<1\), for real \(\xi\) within the ball,
\[
 2\Re\Psi(\xi)\le \|A\xi\|^2-\|\xi\|^2\le-\delta\|\xi\|^2.          \tag{4}
\]
In particular \(P_0=\Re P\succeq\delta I\). Both the transpose in the saddle and the adjoint in the orthogonality relation are essential.

## 3. The bounded-rank oscillatory integral

By the determinant lemma,
\(\det(I+H)=\det(I+BB^T)\det P\). The first factor is bounded above and away from zero as in step 1. The second is bounded above since \(m\) and \(\|P\|\) are bounded. Use a smooth radial cutoff \(\chi(\xi/\sqrt n)\) equal to 1 for \(\|\xi\|\le a\sqrt n/2\) and 0 for \(\|\xi\|\ge a\sqrt n\). On its complementary tail the original integrand admits the crude bound
\[
 |f(A\xi+BG)|\le\exp((\|A\xi\|^2+\|BG\|^2)/2).
\]
Averaging in \(G\) and integrating in \(\xi\) bounds the tail by
\(C\exp(C\sqrt n-c\delta n)\delta^{-m/2}\). This is uniformly bounded since \(\delta n\ge n^{2/3}\).

On the cutoff use (2), with the real change of variables
\[
 x=P_0^{1/2}\xi,\qquad M=P_0^{-1/2}(\Im P)P_0^{-1/2}.
\]
Apart from the bounded first determinant factor and the Gaussian normalization, the modulus of the normalized integral is
\[
 |\det(I+iM)|^{1/2}\left|\int_{\mathbb R^m} e^{-ix^TMx/2} a_n(x)\,dx\right|,
 \qquad
 a_n(x)=\chi(\xi/\sqrt n)R(\xi)\exp(-\|x\|^2/2+W(\xi)).
 \tag{5}
\]
This family of smooth amplitudes has uniformly integrable derivatives of every fixed order. For the decay, put \(y=\sqrt\delta\|\xi\|\). Equations (3)–(4) give
\[
 \Re\Psi\le\min\{-y^2/2,-\|x\|^2/2+C y^3\},
\]
since \(\sqrt{n\delta^3}\ge1\). If \(C y^3\le\|x\|^2/4\), the second bound gives Gaussian decay. Otherwise the first gives \(-c\|x\|^{4/3}\). For derivatives, each \(x\)-derivative costs at most \(\delta^{-1/2}\) times the corresponding \(\xi\)-derivative. Thus the derivatives of \(W\) in \(x\) have at most polynomial growth uniformly by (3), using \(n\delta^3\ge1\) and \(n\delta\ge1\). Derivatives of the cutoff and \(R\) are uniformly bounded. This proves the stated integral control.

For completeness, diagonalize \(M\) orthogonally and let \(J\) index eigenvalues with \(|\lambda_j|\ge1\). The partial Fourier transform of \(a_n\) in those coordinates is bounded in \(L^1\) jointly with the remaining spatial variables, by applying \((1-\Delta_J)^s\) before transformation with \(2s>m\). The derivative bounds are uniform under rotation. Fourier inversion in the coordinates \(J\) now bounds the integral in (5) by
\(C\prod_{j\in J}|\lambda_j|^{-1/2}\). Indeed one can insert damping \(\exp(-\epsilon\|x_J\|^2/2)\), integrate those Gaussians explicitly, and then take \(\epsilon\downarrow0\). Their Fourier transforms are bounded in modulus by \((2\pi)^{|J|/2}\prod_{j\in J}|\lambda_j|^{-1/2}\) in the unnormalized convention. Since the determinant in (5) contributes \(\prod_j(1+\lambda_j^2)^{1/4}\), the bound cancels all potentially large factors. We have proved
\[
                   |F|\le C_\beta\quad(n\delta^3\ge1).             \tag{6}
\]
The fixed-gap estimates were used only for the low block with bounded entry constant. In particular this proof does not assume (1) for smaller gaps.

## 4. Recovering the full gap exponent

First normalize \(\|H\|\le1\), \(|H_{ij}|\le\beta\sqrt{N_iN_j}/n\), and treat the disk of the scalar parameter \(t\). For \(j\ge1\) set
\[
 d_j=2^{-j},\qquad r_j=1-d_j,\qquad D_j=nd_j^3.
\]
On \(|t|\le r_{j+1}\), (4) of CircleAudit gives the absolute bound \((B k/D_j)^k\) for each excess \(k\), because there \(\kappa\le\beta+2\beta^2/d_j\). Here \(B\ge1\) depends only on \(\beta\). Set \(\alpha=1/(4\mathrm e B)\), \(P_j=\lfloor\alpha D_j\rfloor\), and use either
\[
 S_j=\sum_{k<P_j} A_k
 \quad\text{or}\quad
 S_j=\exp\!\left(\sum_{1\le k<P_j}L_k\right).
\]
All steps below concern \(D_j\) above a sufficiently large fixed threshold. Then \(|S_j|\le2\) on \(|t|\le r_{j+1}\) by the geometric ratio bound. Also \(|F|\le C_\beta\) there by (6), since \(D_{j+1}=D_j/8\).

We prove \(\|F-S_j\|_{r_j}\le\exp(-\alpha D_j/8)\), with \(\|\cdot\|_r\) the supremum norm on the closed disk. For \(j=1\), Schwarz gives the bound \((C_\beta+2)(2/3)^{P_1+1}\), sufficient. For \(j>1\), the difference \(S_{j-1}-S_j\) on \(|t|\le r_{j-1}\) is bounded by \(4\exp(-\alpha D_j)\). Indeed the first omitted term is at most \((1/(4\mathrm e))^{P_j}\), \(P_j\ge\alpha D_j/2\), and the remaining terms up to \(P_{j-1}\) decrease geometrically using the bounds for scale \(j-1\). The factor 4 also covers the exponential version. By induction, \(D_{j-1}=8D_j\) therefore gives
\[
 \|F-S_j\|_{r_{j-1}}\le5\exp(-\alpha D_j).
\]
Apply Hadamard's three-circle inequality between \(r_{j-1},r_j,r_{j+1}\). The logarithmic weight of the inner bound is
\[
 \omega=\frac{\log(r_{j+1}/r_j)}{\log(r_{j+1}/r_{j-1})}
 \ge\frac{r_{j-1}}{3r_{j+1}}\ge1/6.
\]
The outer bound \(C_\beta+2\) then gives at most \(C'\exp(-\alpha D_j/6)\), sufficient above a fixed threshold. This proves the induction. Earlier truncations and logarithms now follow exactly as in the fixed-gap argument.

Finally, for general \(\|H\|\le1-\delta\) take \(\widehat H=H/\max(1-\delta,1/2)\), with entry constant at most \(2\beta\). Use the smallest \(j\ge1\) with \(r_j\ge\max(1-\delta,1/2)\). Then \(D_j\ge n\delta^3/8\). Rescaling the parameter in the two approximants proves (1).

## 5. Sharpness for the leading equivalent

In one dimension take \(N_1=n,\ H=-(1-\delta)=-q,\ t=1\), with \(\delta\to0\). If \(n\delta^3\to\infty\), (1) and the first correction of CircleAudit give
\[
 F-1=-\frac{3q^2}{4n\delta^2}-\frac{5q^3}{6n\delta^3}
       +O((n\delta^3)^{-2})\sim-\frac5{6n\delta^3}.
\]
For a direct boundary check, let \(n\delta^3\to L_0\in(0,\infty)\). The substitution \(u=\sqrt\delta\,G\) in the real Gaussian expectation with \(X=i\sqrt q\,G\) gives
\[
 F=\frac{1}{\sqrt{2\pi}}\int_{\mathbb R}
 e^{-u^2/(2\delta)}
 (1+i u\sqrt{q/(n\delta)})^n
 e^{-i u\sqrt{nq/\delta}}\,du
 \ \longrightarrow\
 \mathbb E\exp\!\left(-iG^3/(3\sqrt{L_0})\right).
\]
The integrand is dominated by \(e^{-u^2/2}\) before normalization, and the limit follows by cubic Taylor expansion at each fixed \(u\). Its modulus is strictly below 1 because the limiting phase is not almost surely constant. Thus a fixed bound on \(n\delta^3\), however large, cannot guarantee a vanishing relative error for the leading term.

## 6. Markers at a shrinking gap

For fixed \(\ell=|b|\), denote the ordinary coefficients of \(T_b/T\) from [CircleAudit](CircleAudit.md) by \(U_{b,k}\), including \(U_{b,0}=1\). For admissible \(b\) the bound improves by a factor \(\delta\),
\[
 \left|T_b/T-\sum_{k<p} U_{b,k}\right|\le \delta(C_\ell p/L)^p
 \quad(1\le p\le c_\ell L,\ L\ge D_{*,\ell}).
 \tag{7}
\]
Here \(T_b\) omits the exact falling factor, as in that note. The constants may also depend on \(\beta\).

To check the analogue of (6), let \(F_b=\det(I+H)^{1/2}T_b\), again absorbing \(t\) into \(H\). In (2) use the same tilt, including the same \(u\), for the marked expectation. Its residual factor is
\[
 R_b(\xi)\prod_i(1+\mu_i)^{-b_i},
\]
where \(R_b\) is the fixed-gap marked expectation for \(J\). This follows directly by applying the linear tilt to the polynomial with powers \(N_i-b_i\). Thus \(|R_b-R|\le C_\ell/n\) by the fixed-gap estimate for the ratio, uniformly on the complex ball. The product is bounded there and equal to 1 at \(\xi=0\). By Cauchy, the difference of the two residual factors is \(O_\ell(1/n+\|\xi\|/\sqrt n)\) on the smaller ball and its derivatives of order \(j\ge1\) are \(O_{j,\ell}(n^{-j/2})\). In the \(x\) coordinates this gives a common factor \((n\delta)^{-1/2}\) in every amplitude derivative estimate, allowing one extra power of \(1+\|x\|\). The complementary tail costs at most an extra factor \(e^{\ell/2}\) by the marked integrand bound. Therefore step 3 yields
\[
 |F_b-F|\le C_\ell/\sqrt{n\delta}\qquad(n\delta^3\ge1).            \tag{8}
\]
In particular on the disk \(r_{j+1}\) of step 4 this is at most \(C'_\ell d_j\) when \(D_j\ge8\).

Each positive-excess ratio diagram has at least one distinguished leg. Hence \(v\le2k-1\) and \(e\le3k-1\). Using \(|K_{ij}|\le C/(nd_j)\) there, the absolute sum is bounded by \(d_j(B_\ell k/D_j)^k\), by the same count as for the fixed markers. Repeat step 4 for
\[
 F_b-F\sum_{k<P_j}U_{b,k}.
\]
The outer bound is \(C_\ell d_j\) by (8). On the preceding disk both the previous error and the change of truncation have an extra factor \(d_{j-1}=2d_j\). Thus the three-circle estimate gives \(C_\ell d_j\exp(-\alpha D_j/6)\), again sufficient. In the initial Schwarz estimate the vanishing order is \(P_1\), sufficient since it differs from \(P_1+1\) by a constant. Divide by \(F\) on the target disk, where (1) guarantees \(|F|\ge1/2\). Earlier truncations and rescaling give (7).

For larger perturbations, the shift (7)–(8) of CircleAudit transfers (1) to **all** admissible \(\ell\le c_\beta n\delta^2\) and \(\|\eta\|_\infty\le c_\beta\delta^2\), using the new prefactor and determinant. Indeed \(\kappa\le C_\beta/\delta\) in that contraction, so its allowed \(c_*\) is at least \(c_\beta\delta^2\). It ensures \(\|\mu\|\!_\infty\le\delta/8\), hence \(\|H'\|\le(1-\delta)/(1-\delta/8)^2\le1-3\delta/4\), the new entry constant stays bounded, and \(n'\ge n/2\). Increasing \(D_*\) by a fixed factor suffices. This last assertion concerns the shifted leading term. Equation (7) above concerns the unshifted ratio for bounded marker order.

## 7. Exact zeros at the boundary

The following fixed real frame has 13 row types. In \(\mathbb R\times\mathbb R^6\) let \(a\) be distributed as
\[
 (-\sqrt7,0)\quad\text{with probability }1/8,\qquad
 (1/\sqrt7,\ \pm\sqrt{48/7}\,e_j)\quad\text{each with probability }7/96,
 \quad j=1,\ldots,6 .
\]
Every row has squared norm 7, \(\mathbb E a=0\), \(\mathbb E aa^T=I_7\), and
\[
 \mathbb E(a^T(X,Y))^3
 =\frac6{\sqrt7}\,X\left(\frac{\|Y\|^2}{2}-X^2\right).
 \tag{9}
\]
Indeed \(\mathbb E a_1^3=-6/\sqrt7\) and \(\mathbb E a_1 a_{j+1}^2=1/\sqrt7\), with other mixed third moments zero.

For \(96\mid n\), use \(n\) rows \(a_i\) with exactly these frequencies and form \(V\) with rows \(a_i^T/\sqrt n\). Take \(N_i=1\) and
\[
 \Gamma=H=-(1-\delta)VV^T,\qquad t=1.
\]
Then \(V^TV=I_7,\ V^T\mathbf1=0,\ \|H\|=1-\delta,\ |H_{ij}|\le7/n\). Every linear coefficient equals 1. The matrix is real negative semidefinite of rank seven. Equivalently, collect identical rows into 13 classes of counts \(N_i\) and take \(Q_{ij}=-(1-\delta)a_i^Ta_j/n\), since the repeated Gaussian factors combine into powers and the nonzero normalized spectrum is unchanged.

Fix \(L>0\) and set \(\delta=(L/n)^{1/3}\). In the seven-dimensional expectation, use \(G=(X,Y)\) standard real Gaussian. Changing the integration variable by \(\sqrt\delta\) cancels the factor \(\det(I+H)^{1/2}=\delta^{7/2}\). The integral for \(F\) then has integrand, before Gaussian normalization,
\[
 e^{-\|G\|^2/(2\delta)}
 \prod_{i=1}^n(1+i\sqrt{(1-\delta)/(n\delta)}\, a_i^TG).
\]
Its modulus is bounded by \(e^{-\|G\|^2/2}\), using \(\sum_i a_i a_i^T=nI\). In the logarithmic Taylor expansion at each fixed \(G\), the linear terms cancel, the quadratic terms give the usual Gaussian exponent and the fourth and higher terms cost \(O_G(1/(n\delta^2))=o(1)\). By (9) and dominated convergence the real limit is
\[
 F\ \longrightarrow\ I(B)=
 \mathbb E\exp\!\left(i B X(\|Y\|^2/2-X^2)\right),\qquad
 B=\frac2{\sqrt{7L}}.
 \tag{10}
\]
The sign of the phase is immaterial by symmetry.

**The limiting characteristic function changes sign.** It equals 1 at zero and is negative for all sufficiently large \(B>0\). Indeed, integrate first in the six coordinates of \(Y\) to get
\[
 I(B)=\frac1{\sqrt{2\pi}}\int_\mathbb R
             e^{-x^2/2-i B x^3}(1-iBx)^{-3}\,dx.
\]
Set \(x=B^{-1/3}u,\ \epsilon=B^{-2/3}\). Since \(\int_{\mathbb R}(\epsilon-iu)^{-3}du=0\), we have
\[
 \sqrt{2\pi}B^{7/3} I(B)=J_\epsilon
 =\int_\mathbb R\frac{e^{-\epsilon u^2/2-iu^3}-1}{(\epsilon-iu)^3}\,du
 \ \longrightarrow\ J_0=-2\int_0^\infty\frac{\sin(u^3)}{u^3}\,du<0.
 \tag{11}
\]
For \(|u|\le1\) the numerator is bounded by \(\epsilon u^2/2+|u|^3\), which after division by \((\epsilon^2+u^2)^{3/2}\) is uniformly bounded. For \(|u|\ge1\) use \(2/|u|^3\). The integral from 0 to 1 of \(\sin(u^3)/u^3\) is at least \(5/6\) and the absolute tail is at most \(1/2\). Hence \(J_0\le-2/3\).

If explicit endpoint constants are desired, \(B=1000\) suffices for negativity. For \(0<\epsilon<1\) one has
\[
 |J_\epsilon-J_0|\le\epsilon\left(28/3+(15/2)\log(1/\epsilon)\right).
\]
For the change of the exponential numerator use \(\min(1,\epsilon u^2/2)\) and split the positive half-line at \(\epsilon,\epsilon^{-1/2}\), giving \(\epsilon(4/3+(3/2)\log(1/\epsilon))\) after doubling. For the other change multiply \(\min(u^3,2)\) by \(\min(2/u^3,3\epsilon/u^4)\) and split at \(\epsilon,1\), giving \(\epsilon(8+6\log(1/\epsilon))\). At \(\epsilon=1/100\) the sum is less than \(2/3\). At the other endpoint \(B=1/\sqrt7\), \(I(B)\ge1-9B^2/2>0\) since \(\mathbb E[X^2(\|Y\|^2/2-X^2)^2]=9\).

Take \(L_-=4/(7\cdot10^6)\) and \(L_+=4\) in (10). For every sufficiently large multiple of 96 the values at these two gaps have opposite signs. Continuity gives an **exact zero** with
\[
       (L_-/n)^{1/3}<\delta_n<(L_+/n)^{1/3}.
\]
This family has fixed \(\beta=7\), positive linear coefficients, and no complex phases. It rules out a uniform zero-free statement all the way to gaps \(o(n^{-1/3})\). The endpoint constants serve only to certify the order.

The same order obstruction survives if diagonal activities are forbidden. Keep \(N_i=1\) and write \(q_n=1-\delta_n\) at an exact zero above. Choose \(s\in(0,q_n)\) solving \(s/(1-7s/n)^2=q_n\), and put \(\widetilde H=-sVV^T+(7s/n)I\). Its diagonal vanishes, its off-diagonal moduli are bounded by \(7/n\), its norm is \(s(1-7/n)\) for \(n>14\), and the common singleton is \(c=1-7s/n>0\). The mixed derivative ignores all diagonal quadratic terms when \(N_i=1\). Substituting \(w=cz\) multiplies the old zero derivative by \(c^n\) because \(s/c^2=q_n\). The new exterior exponential is nonzero. Since \(s=q_n+O(n^{-1})\), the gap has the same order. This zero-diagonal variant is indefinite.
