# Signed lattice saddle with a uniform error bound

Private internal derivation. The hypotheses and conclusion below concern an exact integral. No assertion about numerical evaluation is needed.

Let \(\lambda_a\in\mathbb R\) have finite support on \(\mathbb Z_{\ge0}^d\setminus\{0\}\), with missing rates set to zero. Write \(L_a=\sum_i a_i\) and assume, for each \(i\),
\[
 N_i=\sum_a\lambda_a a_i\in\mathbb Z_{>0},\qquad
 b_i=\lambda_{e_i}-\sum_{\lambda_a<0}|\lambda_a|L_a a_i\ge\delta N_i,\qquad
 \sum_a|\lambda_a|L_a^3 a_i\le K N_i .
\]
Here \(\delta>0\), so \(0<\delta\le1\le K\) by \(b_i\le N_i\). Put
\[
 B=\sum_a\lambda_a aa^\top,\quad
 F(\theta)=\sum_a\lambda_a(e^{i a\cdot\theta}-1)-iN\cdot\theta,\quad
 \rho=\sum_i N_i^{-1},\quad M=K^2/\delta^3 .
\]

**Claim.** For \(M\rho\le 1/16\),
\[
 \left|\sqrt{\det(2\pi B)}
 \int_{[-\pi,\pi]^d} e^{F(\theta)}\frac{d\theta}{(2\pi)^d}-1\right|
 \le 13M\rho .
\]

## 1. Nonnegative summands and curvature

Set \(h(t)=1-\cos t\), \(Q=-\Re F\), and write
\[
 Q=\sum_i b_i h(\theta_i)
 +\sum_{\lambda_a>0,\ L_a>1}\lambda_a h(a\cdot\theta)
 +\sum_{\lambda_a<0}|\lambda_a|
 \left[L_a\sum_i a_i h(\theta_i)-h(a\cdot\theta)\right].
\]
Each bracket is nonnegative. Indeed, telescope the \(L_a\) unit-circle factors of \(e^{i a\cdot\theta}\), apply the triangle inequality and Cauchy–Schwarz, and use \(|1-e^{it}|^2=2h(t)\). Its Hessian at zero is \(L_a\operatorname{diag}(a)-aa^\top\succeq0\).

Let \(T=\operatorname{diag}(\sqrt{N_i})\), \(x=T\theta\) and \(A=T^{-1}BT^{-1}\). Then \(\delta I\preceq A\preceq KI\). The lower bound uses the singleton terms and the upper follows by \((a\cdot\theta)^2\le L_a\sum_i a_i\theta_i^2\) and the row bounds. The normalized integral has measure factor \(\sqrt{\det A}\,dx/(2\pi)^{d/2}\).

For any set \(J\) of coordinates and \(G=J^c\), retain the good singleton terms \(b_i h(\theta_i)\), \(i\in G\), and every other summand supported inside \(G\). Call the result \(Q_G\), with Hessian \(A_G^*\) at zero in the \(x_G\) coordinates. Then
\[
 \delta I\preceq A_G^*\preceq A_{GG}\preceq KI,\qquad
 \left|Q_G-\tfrac12 x_G^\top A_G^* x_G\right|
 \le q_G(x):=\frac K{24}\sum_{i\in G}\frac{x_i^4}{N_i}.
 \tag{1}
\]
To see the second estimate, expand the retained brackets. The resulting singleton coefficients lie in \([b_i,\lambda_{e_i}]\) and the other retained rates are unchanged. Use \(|h(t)-t^2/2|\le t^4/24\), \((a\cdot\theta)^4\le L_a^3\sum_i a_i\theta_i^4\) and the original row bounds.

## 2. A Gaussian estimate on every good box

Set \(r^2=3\delta/K<\pi^2\), \(C=K/(\sqrt2\,\delta^2)\), and \(H_G=\{|x_i|\le r\sqrt{N_i},\, i\in G\}\). Write \(X\sim\mathcal N(0,(A_G^*)^{-1})\). We have
\[
 \mathbb E[\mathbf1_{H_G}(X)(e^{q_G(X)}-1)]
 \le \exp\!\left(C\sum_{i\in G} N_i^{-1}\right)-1.
 \tag{2}
\]
In each summand of \(q_G\) replace \(t^4\) by \(f_R(t)\), equal to \(t^4\) up to \(|t|=R=r\sqrt{N_i}\) and \(4R^3|t|-3R^4\) outside. The extension is convex and \(0\le f_R(t)\le\min(t^4,2R^2t^2)\). The modified exponent \(\widetilde q_G\) is convex, so \(e^{\widetilde q_G}-1\) is convex and nonnegative. Add an independent centered Gaussian to \(X\) to obtain \(Y\) of covariance \(\delta^{-1}I\). Conditional Jensen bounds the left side by \(\mathbb E[e^{\widetilde q_G(Y)}-1]\). For each independent component, \(u=K f_R(Y_i)/(24N_i)\le\delta Y_i^2/4\) and
\[
 \mathbb E(e^u-1)\le \frac{K}{24N_i}
 \mathbb E[Y_i^4 e^{\delta Y_i^2/4}]
 =\frac{K}{24N_i}\frac{3\cdot 2^{5/2}}{\delta^2}
 =C/N_i.
\]
Multiplying proves (2). In particular the integral of \(e^{-Q_G}\) over \(H_G\), normalized by \(\sqrt{\det A_G^*}/(2\pi)^{|G|/2}\), is at most \(e^{C\rho}\).

## 3. Central contribution and the phase

Take \(G\) to be all coordinates and omit the subscript. By symmetry the integral is real. Set \(\phi(x)=\Im F(T^{-1}x)\). This odd function satisfies
\[
 \begin{aligned}
 |\partial_i\phi|^2
 &\le \frac1{4 N_i}
  \left(\sum_a|\lambda_a| a_i L_a\right)
  \left(\sum_a|\lambda_a|a_i L_a^{-1}(a\cdot\theta)^4\right),\\
 \|\nabla\phi\|^2
 &\le \frac K4\sum_a|\lambda_a|(a\cdot\theta)^4
 \le\frac{K^2}{4}\sum_i x_i^4/N_i.
 \end{aligned}
\]
Here centering gives the derivative with \(\cos(a\cdot\theta)-1\), and the factor \(L_a^{-1}\) disappears on summation. Gaussian Poincaré gives
\[
 \mathbb E\phi(X)^2\le\delta^{-1}\mathbb E\|\nabla\phi(X)\|^2
 \le 3K^2\rho/(4\delta^3).
\]
For completeness, with \(X'\) an independent copy and \(X_t=tX+\sqrt{1-t^2}X'\), differentiate \(\mathbb E\phi(X)\phi(X_t)\) for \(0<t<1\). Gaussian integration by parts in both copies gives \(\mathbb E[\nabla\phi(X)^\top A^{-1}\nabla\phi(X_t)]\), bounded by the first right-hand side by Cauchy–Schwarz. Integrating from 0 to 1 proves the inequality.

Write \(u=x^\top A x/2-Q\). On \(H\), \(|e^u\cos\phi-1|\le e^q-1+\phi^2/2\) by subtracting \(\cos\phi\) first. Also \(\Pr(X\notin H)\le\rho/(\delta r^2)\) by the union bound and second moments. Thus the central contribution differs from 1 by at most
\[
 e^{C\rho}-1+\left(\frac1{\delta r^2}+\frac{3K^2}{8\delta^3}\right)\rho .
 \tag{3}
\]

## 4. Tail without an exponential loss in dimension

Partition the complement by the nonempty set \(J=\{i:|\theta_i|>r\}\). Pointwise,
\[
 Q\ge Q_G+\delta\sum_{j\in J} N_j h(\theta_j).
\]
The deleted interactions have good-block scaled Hessian \(P=A_{GG}-A_G^*\succeq0\). With \(N_{\min}=\min_i N_i\),
\[
 \operatorname{tr}P
 \le \frac{1}{N_{\min}}
 \sum_{a:\operatorname{supp}(a)\cap J\ne\varnothing}
 |\lambda_a| L_a^2
 \le \frac{K}{N_{\min}}\sum_{j\in J}N_j.
\]
Indeed each unscaled summand has trace at most \(|\lambda_a| L_a^2\), and an incident vector has \(\sum_{j\in J}a_j\ge1\). The Schur complement bound and \(\log(1+s)\le s\) for \(s\ge0\) give
\[
 \sqrt{\frac{\det A}{\det A_G^*}}
 \le K^{|J|/2}\exp\!\left(\frac{K}{2\delta N_{\min}}\sum_{j\in J}N_j\right).
\]
The empty determinant is 1. Since \(h(t)\ge2t^2/\pi^2\) on \([-\pi,\pi]\), the bad one-coordinate integrals in \(dx_j/\sqrt{2\pi}\) are at most
\[
 \frac{\pi}{\sqrt{2\delta}}e^{-\delta r^2 N_j/\pi^2}.
\]
This follows by reserving half the Gaussian exponent for the threshold and integrating the rest on the line. Put \(\beta=\delta r^2/(2\pi^2)\), \(D=\pi\sqrt{K/(2\delta)}\). Since \(1/N_{\min}\le\rho\le1/(16M)\), we have \(K/(2\delta N_{\min})\le \beta\). Summation over nonempty \(J\), using (2), now bounds the total absolute tail by
\[
 e^{C\rho}\left[\prod_j(1+D e^{-\beta N_j})-1\right]
 \le e^{C\rho}\left[e^{D\rho/(e\beta)}-1\right].
 \tag{4}
\]
The last bound uses \(z e^{-z}\le 1/e\).

Combining (3) and (4) gives an error at most
\[
 e^{(C+D/(e\beta))\rho}-1+
 \left(\frac1{\delta r^2}+\frac{3M}{8}\right)\rho .
\]
Now \(C+D/(e\beta)\le c_0 M\), \(c_0=1/\sqrt2+2\pi^3/(3e\sqrt2)<6.1\), and \(1/(\delta r^2)\le M/3\). Use \(e^s-1\le2s\) for \(0\le s\le1\) and \(2c_0+1/3+3/8<13\). This proves the claim.

## 5. A first correction that handles rare jumps

Under the same assumptions, let \(I\) denote the normalized integral, \(\tau=M\rho\le 1/16\), and \(X\sim\mathcal N(0,A^{-1})\). Recall \(u=x^\top A x/2-Q\), \(\phi=\Im F\), and \(|u|\le q\) globally. Then
\[
 |I-1-\Delta|\le 100\tau^2,\qquad
 \Delta=\mathbb E[u(X)-\phi(X)^2/2].
 \tag{5}
\]
The correction is explicit. With \(s_a=a^\top B^{-1}a\) and \(c_{ab}=a^\top B^{-1}b\), the Gaussian characteristic function gives
\[
 \begin{aligned}
 \mathbb Eu &=\sum_a \lambda_a(e^{-s_a/2}-1+s_a/2),\\
 \mathbb E\phi^2
 &=\sum_{a,b}\lambda_a\lambda_b
 \left[e^{-(s_a+s_b)/2}\sinh(c_{ab})
 +c_{ab}(1-e^{-s_a/2}-e^{-s_b/2})\right].
 \end{aligned}
\]
These are algebraic evaluation formulas, with no claim about floating-point cancellation.

**Proof of (5).** Gaussian eighth moments and Minkowski give
\[
 \|q\|_2\le \frac{\sqrt{105}}{24}\frac{K\rho}{\delta^2}
 \le \frac{\sqrt{105}}{24}\tau,\qquad
 \big\|\,\|\nabla\phi\|^2\,\big\|_2\le
 \frac{\sqrt{105}}4\,\delta\tau.
\]
Apply Gaussian Poincaré to \(\phi^2\), then Cauchy–Schwarz. For \(W=\|\phi^2\|_2\) this gives
\[
 W^2\le (3\tau/4)^2+\sqrt{105}\,\tau W,\qquad W\le 11\tau.
\]
Using the convex increasing function \(v\mapsto v^2 e^v\) on \(v\ge0\) in the argument of (2) gives
\[
 \mathbb E[\mathbf1_H q^2 e^q]\le
 \mathbb E[\widetilde q(Y)^2 e^{\widetilde q(Y)}]
 \le e^{C\rho}\left(\frac{\sqrt{105\cdot 2^{9/2}}}{24}
 \frac{K\rho}{\delta^2}\right)^2\le 4.4\tau^2.
\]
Indeed, tilt the independent coordinates by \(e^{u_i}\) with \(u_i=K f_R(Y_i)/(24 N_i)\), and apply Minkowski under this product probability. The normalizing constant is at most \(e^{C\rho}\) and each tilted second moment is bounded by \(\mathbb E[u_i^2 e^{u_i}]\) since \(\mathbb E e^{u_i}\ge1\). Use \(\mathbb E[Y_i^8e^{\delta Y_i^2/4}]=105\cdot2^{9/2}/\delta^4\).

The pointwise difference between \(e^u\cos\phi\) and \(1+u-\phi^2/2\) is bounded by
\[
 q^2e^q/2+ q\phi^2/2+\phi^4/24
\]
by expanding \(e^u\) first. Its expected value on \(H\) is at most
\((2.2+11\sqrt{105}/48+121/24)\tau^2<10\tau^2\).
The missing Gaussian mass is at most \(3\rho^2/(\delta^2r^4)\le\tau^2/3\) by fourth moments. Thus the integral of \(|1+u-\phi^2/2|\) outside \(H\) against this Gaussian is at most
\[
 \left(\tfrac13+(\sqrt{105}/24+11/2)/\sqrt3\right)\tau^2<4\tau^2 .
\]
Finally use the product expression in (4), now with
\(\sum_j e^{-\beta N_j}\le4\rho^2/(e^2\beta^2)\). Using the original first-order bound in the exponent, the absolute integral outside \(H\) is at most
\[
 \exp((C+D/(e\beta))\rho)\frac{4D}{e^2\beta^2}\rho^2
 \le e^{6.1/16}\frac{16\pi^5}{9e^2\sqrt2}\tau^2<80\tau^2 .
\]
Here \(K^{5/2}/\delta^{9/2}\le M^2\). The three estimates prove (5).

## 6. Obstruction to a correction using just the cubic and quartic cumulants

In dimension one fix \(\alpha>0\). Take integer \(m\to\infty\), \(N=m^2\), \(\lambda_m=\alpha/m^2\) and \(\lambda_1=N-\alpha/m\). These rates are positive for large \(m\) and satisfy the assumptions with \(\delta=1/2\) and \(K=1+\alpha\). Then \(B=N+\alpha-\alpha/m\). Formula (5) gives
\[
 I=1+\frac{-1/12+\alpha(e^{-1/2}-1/2)}{N}+O_\alpha(N^{-3/2}).
\]
Indeed \(s_1=1/B\), \(s_m=N/B\to 1\), so \(\mathbb Eu=[1/8+\alpha(e^{-1/2}-1/2)]/N+O_\alpha(N^{-2})\). For a standard normal \(Z\), the phase evaluated at angular variable \(Z/\sqrt B\) is
\[
 -\lambda_1 Z^3/(6B^{3/2})+O_{L^2,\alpha}(N^{-1}).
\]
Taylor's remainder for the singleton is \(O_{L^2,\alpha}(N^{-3/2})\) and the rare jump has rate \(\alpha/N\) with bounded Gaussian argument in \(L^2\). Consequently \(\mathbb E\phi^2=5/(12N)+O_\alpha(N^{-3/2})\).

In contrast, using \(\kappa_j=\sum_a\lambda_a a^j\), the classical cubic and quartic correction is
\[
 \frac{\kappa_4}{8B^2}-\frac{5\kappa_3^2}{24B^3}
 =\frac{-1/12+\alpha/8}{N}+O_\alpha(N^{-3/2}).
\]
The coefficients differ because \(e^{-1/2}<5/8\). Thus the fourth row bound alone permits an order-\(1/N\) error from truncating the trigonometric functions at these degrees, even for positive rates.
