# Growing dimension and rare high-degree interactions

Private proposed algorithm. The input is a polynomial exponent with real coefficients, a verified positive tilt and its desired integer orders. This construction covers large monomial degrees without an exponential moment assumption. It computes a mixed derivative and individual coefficient gradients from the **same** matrix. The error bound is relative even for allowed negative coefficients.

## 1. Normalization

For \(f(z)=\exp(\sum_a c_a z^a)\) take \(a\in\mathbb N^d\setminus\{0\}\), arbitrary finite support, and a positive vector \(w\). A constant term can be extracted separately. Let \(\lambda_a=c_a w^a\), \(l_a=|a|_1\). Assume
\[
 \sum_a\lambda_a a_i=N_i\in\mathbb Z_{>0},\qquad
 \lambda_{e_i}-\sum_{\lambda_a<0}|\lambda_a| l_a a_i\ge\delta N_i,\qquad
 \sum_a|\lambda_a| l_a^3 a_i\le K N_i .                             \tag{1}
\]
The constants satisfy \(0<\delta\le1\le K\). In fact the exact balance in the first test may be replaced by the residual described below. Define
\[
 B=\sum_a\lambda_a aa^\top,\quad
 \rho=\sum_i 1/N_i,\quad M=K^2/\delta^3,\quad
 V_b=M\rho+b^\top B^{-1}b .
\]
The marked output \(D^N(z^b f)(0)\) is the value at \(b=0\), an ordinary coefficient gradient at \(b=a\), or an arbitrary further coefficient partial at the sum of its marker vectors. A marker exceeding the target in any coordinate gives zero. The formula is
\[
 D^N(z^b f)(0)=
   \frac{N!\,w^{b-N} e^{\sum_a\lambda_a}}{\sqrt{\det(2\pi B)}} I_b,\quad
 I_b=\sqrt{\det(2\pi B)}\int_{[-\pi,\pi]^d}
      \exp\left(\sum_a\lambda_a(e^{ia\cdot\theta}-1)-i(N-b)\cdot\theta\right)
                      \frac{d\theta}{(2\pi)^d}.
\]
For an inexact saddle replace \(b\) **only in \(V_b\) and the centered phase** by \(\widehat b=b+\sum_a\lambda_a a-N\). Keep the true target, prefactor and \(B\). The proof uses (1) after this replacement only through its last two inequalities and the stated bounds on \(\delta,K\). Thus a numerical tilt with a certified residual suffices.

## 2. Algorithm and error

Let \(\Theta\sim\mathcal N(0,B^{-1})\) and set
\[
 H_b(\theta)=\sum_a\lambda_a\left(e^{ia\cdot\theta}-1-ia\cdot\theta+
               \tfrac12(a\cdot\theta)^2\right)+i\widehat b\cdot\theta .
\]
For a positive integer \(p\) return the finite sum
\[
                  J_{b,p}=\sum_{j=0}^{2p-1}\mathbb E[H_b(\Theta)^j]/j! .
\]
**Claim.** If \(pV_b\le 10^{-4}\), then
\[
                |I_b-J_{b,p}|\le(2500pV_b)^p,\qquad I_b>1/2 .        \tag{2}
\]
Consequently the quadrature-free finite expression has relative error at most \(2(2500pV_b)^p\). All constants are independent of the dimension and the maximum degree. The constants are conservative. For the unmarked case [an independent argument](GaussianCrit.md) gives sharper first and second order bounds.

There is no need to draw Gaussian samples. For a formal variable \(v\), put \(\Lambda=\sum_a\lambda_a\), \(g=b-N\), and \(\|y\|_*^2=y^\top B^{-1}y\) without complex conjugation. The first \(2p\) coefficients of
\[
 (1-v)^{-d/2} e^{-v\Lambda}\!
 \sum_{l=0}^{2p-1}\frac{v^l}{l!}
 \sum_{a_1,\ldots,a_l}\left(\prod_j\lambda_{a_j}\right)
 \exp\left(-\frac{\|a_1+\cdots+a_l+vg\|_*^2}{2(1-v)}\right)            \tag{3}
\]
sum to \(J_{b,p}\). Expand the interaction exponential inside \(\mathbb E\exp(vH_b)\), integrate the remaining Gaussian and take the coefficients. This identity holds in a neighborhood of zero for each fixed input. It also follows by differentiating the Gaussian characteristic function. The constant-frequency factor for a tuple depends only on its total vector, so all markers reuse it, the inverse covariance calculation, and the determinant. The basis changes the treatment of large jumps. Each jump keeps its full phase.

With \(m\) listed monomials, enumerating multisets of fewer than \(2p\) interactions costs at most \(\binom{m+2p-1}{2p-1}\) tuple types. Precompute the Gram entries \(a^\top B^{-1} a'\) and products with \(N\). This gives polynomial arithmetic cost in the input size and number of requested markers at fixed \(p\). For binary rational rates, polynomial bit precision suffices at fixed \(p\) for a target absolute accuracy on the normalized sum. In (3), after extraction of \(e^{-\|\sum a_j\|_*^2/2}\), every remaining coefficient is rational with polynomial bit size by the inverse matrix formula and bounded truncation order. Sum these rationals times numbers in \([0,1]\), allowing absolute guard bits for their magnitudes and term count. When an exponential argument is sufficiently negative its contribution is below the rounding budget. Otherwise it is evaluated by ordinary range reduction. The outer prefactor is evaluated in a logarithmic or binary-scaled representation using [log factorials](../Fiber/BitReview.md). This assumes explicitly available rational rates and tilt, or suitable enclosures. The error estimate separates truncation from arithmetic error.

## 3. Uniform bound on the central box

Scale \(x_i=\sqrt{N_i}\theta_i\), set \(T=\operatorname{diag}(\sqrt{N_i})\), \(A=T^{-1}BT^{-1}\), \(X=T\Theta\), and \(Q(x)=K\sum_i x_i^4/(24N_i)\). Write \(H_b=U+i\psi\) in these coordinates. The [curvature and phase estimates](GaussianCrit.md) give
\[
 \delta I\preceq A\preceq KI,\quad |U|\le Q,\quad
 \|\nabla(\psi-\widehat b\cdot T^{-1}x)\|^2
                      \le K^2\sum_i x_i^4/(4N_i).
\]
Indeed use \(|\cos u-1+u^2/2|\le |u|^4/24\), the chord inequality on a product of unit complex numbers and weighted Cauchy–Schwarz. The third inequality uses centering and \(|\cos u-1|\le u^2/2\).

Let \(\mathcal B\) be the box \(|x_i|\le r\sqrt{N_i}\) with \(r^2=3\delta/(2K)\). By the tangent extension argument in Section 2 of the linked proof,
\[
              \mathbb E[\mathbf1_{\mathcal B}e^{2Q(X)}]
                    \le \exp(\sqrt2 K\rho/\delta^2)\le e^{2V_b}.
\]
For detail, continue \(x_i^4\) linearly along its tangent at each endpoint. This convex function is bounded by both \(x_i^4\) and \(2r^2N_i x_i^2\). Add independent Gaussian noise to raise the covariance to \(\delta^{-1}I\), and use conditional Jensen on the exponential of the convex sum. For each resulting scalar \(Y\) the factor above one is bounded in expectation by \(K\mathbb E[Y^4 e^{\delta Y^2/4}]/(12N_i)=\sqrt2 K/(\delta^2 N_i)\).

For \(s\ge2\) the standard normal \(L^s\) norm is at most \(\sqrt{s}\). Thus
\[
 \|Q(X)\|_s\le \tfrac23 s^2 V_b,\qquad
 \|\psi(X)\|_s\le(1+\pi/2)s^{3/2}\sqrt{V_b}.
\]
To see the second estimate, the centered nonlinear phase is odd. For any such function \(F\), subtract an independent copy and rotate from \(X\) to \(X'\) along \(X_t=X\cos t+X'\sin t\). The velocity is independent of position with covariance \(A^{-1}\). Jensen, integration along the arc and the normal moment bound give
\(\|F(X)\|_s\le(\pi/2)\sqrt{s/\delta}\,\|\|\nabla F(X)\|\|_s\).
Apply the displayed gradient inequality. The linear shift contributes at most \(\sqrt{s\,\widehat b^\top B^{-1}\widehat b}\).

In particular \(\|H_b\|_{4p}\le32p^{3/2}\sqrt{V_b}\). The Taylor remainder integrated on the central box, by Cauchy–Schwarz and the integral form of the exponential remainder, is at most
\[
 e^{V_b}\|H_b\|_{4p}^{2p}/(2p)!
               \le e^{V_b}(16e)^{2p}(pV_b)^p .
\]

## 4. The two omitted tails

For the Gaussian polynomial outside the box use
\[
 \Pr(X\notin\mathcal B)\le 2\sum_i e^{-N_i/(2M)}
                  \le (8/e)V_b e^{-1/(4V_b)}.
\]
The last step splits the exponent in half and uses \(N_i/M\ge 1/V_b\). Cauchy–Schwarz bounds the integrated polynomial tail by the square root of this probability times \(\exp(32p^{3/2}\sqrt{V_b})\), at most \(e^{-1/(10V_b)}\) under (2).

For the original torus outside the box, use the nonnegative decomposition of its damping from [Sections 1 and 4](GaussianCrit.md). Each negative rate is grouped with the allotted singleton damping to give the nonnegative bracket
\[
 |\lambda_a|\left(l_a\sum_i a_i(1-\cos\theta_i)-(1-\cos(a\cdot\theta))\right).
\]
On the region with bad coordinates \(J\ne\varnothing\), drop all nonsingleton terms and brackets touching \(J\). Keep the reserved singleton damping on \(J\). The normalized good-block Hessian \(A_*\) has eigenvalues at least \(\delta\). Its difference from the principal good block of \(A\) is a loss of positive semidefinite curvature with trace at most \(K\sum_{i\in J}N_i/\min_j N_j\) by the row bounds. The resulting square-root determinant cost by a Schur complement and \(\log(1+x)\le x\) is at most
\[
 K^{|J|/2}\exp\left(\frac{K}{2\delta\min_i N_i}\sum_{i\in J}N_i\right).
\]
The normalized good integral is bounded by \(e^{2V_b}\) using the same tangent argument. Each bad-coordinate integral with measure \(dx_i/\sqrt{2\pi}\) is at most
\(\pi(2\delta)^{-1/2}e^{-\delta r^2N_i/\pi^2}\)
by \(1-\cos u\ge2u^2/\pi^2\) on the principal interval. The determinant cost in the exponent consumes less than half this decay since \(M\rho\le10^{-4}\). Thus with \(\alpha=\delta r^2/(2\pi^2)\), \(D_0=\pi\sqrt{K/(2\delta)}\), the total is bounded by
\[
 e^{2V_b}\left[\exp\left(\sum_i D_0 e^{-\alpha N_i}\right)-1\right]
 \le 50 V_b e^{-1/(28V_b)} .
\]
Here \(\alpha\ge1/(14M)\) and \(D_0/\alpha\le30M\). The marker affects only the phase. Combining the tails by \(e^{-1/(28V_b)}\le(28pV_b/e)^p\) with the central error proves (2). At \(p=1\), \(J_{b,1}=1+\mathbb E U\) by oddness, and \(|\mathbb E U|\le K\rho/(8\delta^2)\). This gives the stated lower bound throughout the claimed range.

The estimate controls the finite expression even when a long interaction has size of order one in standardized units. The [rare-jump example](GaussianCrit.md) explains why a fixed quartic truncation of each phase can fail at that scale. Equation (2) is a truncation guarantee. It does not make ordinary floating-point evaluation of (3) stable.


## 5. Retaining the linear phase exactly

One can use a much larger shift range by retaining the entire phase of the marker. Let \(\mu=\sum_a\lambda_a a\), \(h=b+\mu-N\), \(H_*=H_b-i h\cdot\theta\) and \(\tau=M\rho\). Use
\[
 \widetilde J_{b,p}=\sum_{j=0}^{2p-1}
         \mathbb E[e^{ih\cdot\Theta}H_*(\Theta)^j]/j!.
\]
Then \(|I_b-\widetilde J_{b,p}|\le(2500p\tau)^p\) for \(p\tau\le10^{-4}\), uniformly in every real shift. The external factor has absolute value one throughout the proof. In (3) replace the vector inside the squared norm by \(\sum a_j+h-v\mu\). This leaves the logarithm of the exponential quadratic in \(v\) divided by \(1-v\), and each coefficient is still accessible by univariate arithmetic. Add the analytic error to the computed ball **before** testing positivity and taking a log. The uniform statement is an absolute error on a normalized integral. For relative accuracy use the actual interval or the [separate lower bounds](GrowingAudit.md).

The [internal audit](GrowingAudit.md) checks (2), the external-phase variant and signed counterexamples. The [literature comparison](GaussianPrior.md) distinguishes results under dilation of a fixed signed kernel from uniform finite error over varying supports. Fixed-kernel expansions already exist at every fixed order.
