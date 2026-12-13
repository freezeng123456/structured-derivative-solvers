# A disk proof for complex quadratic coefficients

Private internal mathematical review, 13 December 2026. The proposed argument works. The large disk is used for an analytic remainder, never for convergence of an infinite series of diagrams. The result below includes singular complex covariances, bounded markers, and a transfer to a positive fraction of deletions. It gives no floating-point stability guarantee.

## The assertion

Take positive integers \(N_i\), \(D=\operatorname{diag}(N)\), \(n=\sum N_i\), and complex symmetric \(\Gamma\). Write \(Q=D^{-1}\Gamma D^{-1}\), \(H=D^{1/2}QD^{1/2}\). Assume
\[
 \|H\|_2\le q=1-\delta<1,\qquad |Q_{ij}|\le\beta/n
\]
with fixed \(0<\delta\le1\), \(\beta\ge0\). The norm uses conjugation, while pairings and polynomial expressions use transposes. Put
\[
 T(t)=\frac{\exp(t\mathbf1^T\Gamma\mathbf1/2)}{\prod_i N_i^{N_i}}
 \partial_z^N \exp\!\left((N-t\Gamma\mathbf1)^Tz+t z^T\Gamma z/2\right)\Big|_{z=0},
 \qquad F(t)=\det(I+tH)^{1/2}T(t)
\]
using the branch from \(t=0\).

For all sufficiently large \(n\), uniformly on \(|t|\le1\),
\[
 \left|F(t)-\sum_{k=0}^{p-1} A_k(t)\right|\le (Cp/n)^p,\qquad
 \left|\log F(t)-\sum_{k=1}^{p-1} L_k(t)\right|\le (Cp/n)^p
 \tag{1}
\]
for \(1\le p\le cn\), where \(A_0=1\). All constants depend only on \(\delta,\beta\). In particular \(T\ne0\), the logarithm continues from zero, and division of the first error by \(|F|\) costs a factor at most two. Any fixed larger closed disk of radius \(\rho\) with \(\rho q<1\) follows by replacing \(\Gamma\) by \(\rho\Gamma\). This also permits Cauchy estimates for derivatives.

Use the symmetric kernel
\[
 K=D^{-1/2}tH(I+tH)^{-1}D^{-1/2}=(I+tQD)^{-1}tQ.
\]
For \(A_k\) sum over ordered lists of \(v\) ordinary vertices of degrees \(m_j\ge3\) with \(\sum_j(m_j-2)=2k\). Label vertex \(j\) by \(i_j\) and assign it weight \((-1)^{m_j-1}N_{i_j}/m_j\). Pair its distinguishable legs and those of the other vertices in all ways. Each pair has weight \(K_{i_a i_b}\), allowing loops and multiple edges. Sum over the labels and pairings and divide by \(v!\). For \(L_k\) retain connected pairings. The first correction is
\[
 A_1=L_1=-\tfrac34\sum_i N_i K_{ii}^2+
 \sum_{ij}N_iN_j\big(\tfrac12 K_{ii}K_{ij}K_{jj}+\tfrac13 K_{ij}^3\big).
 \tag{2}
\]

## Proof

**An ordinary expectation on a larger disk.** Realize a centered Gaussian \(X\) with \(\mathbb E XX^T=tH\) by a Takagi decomposition \(H=U\Sigma U^T\), \(X=\sqrt t\,U\Sigma^{1/2}G\), where \(G\) is real standard normal. Put \(y=D^{-1/2}X\). Completing the linear term gives exactly
\[
 T(t)=\mathbb E e^{-N^T y}\prod_i(1+y_i)^{N_i}.
 \tag{3}
\]
Indeed the tilt by \(-N\) supplies \(\exp(tN^TQN/2)\) and translates \(y\) by \(-tQN\). Expanding the shifted polynomial gives the displayed derivative. This identity follows from the Gaussian moment-generating function and needs no nonsingular inverse. The square root of \(t\) has no effect on the expectation.

Take \(R=1+\delta/2\), so \(Rq<1\). The elementary inequality \(|1+w|\le\exp(\Re w+|w|^2/2)\) bounds the absolute integrand by \(\exp(\|X\|^2/2)\). Thus
\[
 \sup_{|t|\le R}|T(t)|\le\prod_j(1-R\sigma_j)^{-1/2}
 \le\exp\big(R\|H\|_*/[2(1-Rq)]\big).
\]
Here \(\sigma_j\) are singular values. The same last bound holds for \(|\det(I+tH)^{1/2}|\) by the trace-log series and \(|\operatorname{tr} H^a|\le q^{a-1}\|H\|_*\). Since \(\|H\|_F\le\beta\) and \(d\le n\), \(\|H\|_*\le\beta\sqrt n\). Consequently \(\sup|F|\le \exp(a\sqrt n)\) there with \(a=R\beta/(1-Rq)\).

**Only a formal quadratic tilt.** For any polynomial \(P\),
\[
 \det(I+tH)^{1/2}\mathbb E\big[e^{-X^TX/2}P(y)\big]=\mathcal W_K P,
\]
where \(\mathcal W_K\) means Wick pairing with symmetric covariance \(K\). To see this, insert \(P=\exp(u^Ty)\) and differentiate at \(u=0\). With \(B=\sqrt t\,U\Sigma^{1/2}\), the real Gaussian integral has matrix \(I+B^TB\), with positive definite real part since \(\|B^TB\|<1\). Its determinant is \(\det(I+tH)\), and \(B(I+B^TB)^{-1}B^T=tH(I+tH)^{-1}\). The Gaussian formula here also follows by analytic continuation from real matrices of small norm.

Apply this identity coefficientwise at \(t=0\) after extracting \(\exp(-X^TX/2)\) from (3). The residual series is
\[
 \exp\!\left(\sum_i N_i\sum_{m\ge3}(-1)^{m-1}y_i^m/m\right).
\]
At any Taylor degree \(j\), truncation at total leg degree \(2j\) suffices on both sides. This follows on the left from \(y\propto\sqrt t\) and on the right from \(K=O(t)\). The Taylor coefficients of (3) can be integrated termwise near zero by Gaussian domination. No pointwise logarithm of \(1+y_i\) on the contour is used. Hence, as formal Taylor series in \(t\), \(F=\sum A_k=\exp(\sum L_k)\), by splitting pairings into connected components with the stated \(1/v!\). Every term of \(A_k\) for \(k>0\) has \(e=k+v\ge k+1\) pairs. This last degree bound controls the analytic remainder.

**Uniform absolute estimates for one excess.** The row bounds \(\|H_{i:}\|_2\le \beta\sqrt{N_i/n}\), symmetry and \(tH(I+tH)^{-1}=tH-t^2H(I+tH)^{-1}H\) give
\[
 \sup_{|t|\le R}|K_{ij}|\le\kappa/n,\qquad
 \kappa=R\beta+R^2\beta^2/(1-Rq).
\]
No normality of \(H\) was used. For each \(1\le v\le2k\), there are \(\binom{2k-1}{v-1}\) degree lists. With \(e=v+k\le3k\),
\[
 (2e-1)!!/v!\le 2^e e!/v!\le 2^e(3k)^k.
\]
The index sum of the vertex moduli is at most \(n^v/3^v\). With \(x=2\kappa/3\), the entire absolute sum at excess \(k\) is therefore at most
\[
 (6\kappa k/n)^k\sum_{v=1}^{2k}\binom{2k-1}{v-1}x^v
 =(6\kappa k/n)^k x(1+x)^{2k-1}\le(Bk/n)^k,\qquad
 B=\max\{1,6\kappa(1+x)^2\}.
 \tag{4}
\]
This controls any subset, including connected pairings.

**From formal matching to a relative remainder.** Let \(P=\lfloor n/(2\mathrm e B)\rfloor\). Consecutive bounds \(u_k=(Bk/n)^k\) for \(1\le k<P\) satisfy \(u_{k+1}/u_k\le\mathrm e B(k+1)/n\le1/2\). Both
\[
 S=\sum_{k<P} A_k,\qquad E=\exp\!\left(\sum_{1\le k<P}L_k\right)
\]
are bounded by 2 on \(|t|\le R\) for large \(n\). The analytic functions \(F-S,F-E\) vanish to order at least \(P+1\). The maximum principle applied after division by \(t^{P+1}\) bounds both on \(|t|\le1\) by
\[
 (\exp(a\sqrt n)+2)R^{-P-1}\le e^{-\gamma n},\qquad
 \gamma=\log R/(4\mathrm e B)
 \tag{5}
\]
for large \(n\). In particular \(F=1+O(1/n)\). For the log use \(\log F=\sum_{k<P,\ k\ge1}L_k+\log(F/E)\), with the last log small by (5). No zero-free premise on the outer disk is needed. Truncating either sum earlier costs at most \(2(Bp/n)^p\), and \(\inf_{p>0}(Cp/n)^p=\exp[-n/(\mathrm e C)]\). Increasing \(C\) by a fixed factor proves (1) for \(1\le p\le P\).

## Fixed markers and gradients

Replace the exponential in the derivative defining \(T\) by \(z^b\) times that exponential. The derivative vanishes for any \(b_i>N_i\). Otherwise the resulting quantity equals \(f_b T_b\), where
\[
 f_b=\prod_i\frac{(N_i)_{\underline{b_i}}}{N_i^{b_i}},\qquad
 T_b=\mathbb E e^{-N^Ty}\prod_i(1+y_i)^{N_i-b_i}.
\]
Here \(T_0=T\). The factor \(f_b\) is exact, even for \(N_i=1\). Singletons give derivatives with respect to linear coefficients and pairs give the quadratic ones, using the factor \(1/2\) for diagonal quadratic arguments in the symmetric convention.

For bounded \(\ell=|b|\), the ratio \(T_b/T\) obeys (1) with the coefficient rule above and one distinguished factor \(\prod_i(1+y_i)^{-b_i}\). Retain only pairings whose every component meets this distinguished vertex. The empty pairing contributes 1. In particular
\[
 T_b/T=1+\tfrac12(b^TKb+\sum_i b_i K_{ii})
             -\sum_{ij} b_i N_j K_{ij}K_{jj}+O(n^{-2}).
 \tag{6}
\]
To prove this, the integrand for \(T_b\) in modulus is at most \(\exp(\|X\|^2/2+\ell/2)\) since \(\Re w+|w|^2/2\ge-1/2\). At degree \(h\) the coefficient mass of the distinguished factor is \(\binom{\ell+h-1}{h}\) for \(\ell\ge1\), and \(h+\sum(m_j-2)=2k\). The previous pairing bound still holds, now with \(v=0\) allowed when \(h=2k\). After summing over \(h\), (4) is multiplied by at most \(\binom{\ell+2k}{\ell}\le 2^{\ell+2k}\). Here one uses the final bound \((Bk/n)^k\) for each fixed \(h\), including the term with \(v=0\). Use an enlarged \(B\). With \(v=0\) the first omitted power can now be \(t^P\). Divide by \(t^P\) instead of \(t^{P+1}\) in (5) and absorb the fixed factor \(R\) into the outer bound. Removing all ordinary connected components gives the formal ratio by the same exponential formula. If \(U\) denotes the truncated ratio, apply (5) to \(\det(I+tH)^{1/2}T_b-U F\), then divide by \(F\) on the inner disk. Terms with distinguished degree two and with degree one paired to a cubic give (6).

## Transfer to many deletions and a complex field

The original theorem extends to **all** admissible \(b\) with \(\ell\le c_* n\), for some fixed \(c_*>0\). It even permits a small change of the normalized singleton field. For
\[
 T_{b,\eta}=\mathbb E e^{-N^Ty}\prod_i (1+\eta_i+y_i)^{N'_i},\qquad N'=N-b,
\]
take \(|t|\le1\), \(\|\eta\|_\infty\le c_*\). This corresponds to adding \(D\eta\) to the original linear coefficient, while retaining the same exterior normalization. Define
\[
 g=N'/(1+\mu)-N,\qquad
 \mu=\eta+tQg.
\]
Products and divisions of vectors here are entrywise. Using \((I+tQD)^{-1}=I-KD\), solve equivalently
\[
 \mu=(I-KD)\eta+K\left[-b+\frac{b\mu+N\mu^2}{1+\mu}\right].
 \tag{7}
\]
For a concrete choice take \(r=\min\{1/8,\delta/8,1/[32(1+\kappa)]\}\) and \(c_*=r/[8(1+\kappa)]\). On \(\|\mu\|_\infty\le r\), the right side has norm at most
\[
 (1+\kappa)c_*+\kappa(c_*+r^2)/(1-r)<r.
\]
Its Lipschitz constant is at most \(\kappa(c_*+2r+r^2)/(1-r)^2<1/2\). These follow by summing the scalar bounds and using \(|K_{ij}|\le\kappa/n\). The fixed point is unique in this ball, analytic from the zero perturbation.

Tilt the expectation by \(g\), translating by \(h=tQg=\mu-\eta\), and then divide each random coordinate by \(1+\mu_i\). The exact identity is
\[
 T_{b,\eta}
 =\exp\!\left(\sum_iN_i'\log(1+\mu_i)-N^T h-g^T h/2\right)
 \mathbb E\prod_i(1+y'_i)^{N'_i}e^{-{N'}^Ty'},
 \qquad y'_i=y_i/(1+\mu_i).
 \tag{8}
\]
Indeed the tilt contributes \(g^Th/2\) and the remaining exponential contributes \(-(N+g)^Th\). This verifies the sign and half factor. Drop coordinates with \(N'_i=0\). For the remaining \(n'=n-\ell\), the new covariance and its normalized form are
\[
 Q'_{ij}=tQ_{ij}/[(1+\mu_i)(1+\mu_j)],\qquad
 H'=\operatorname{diag}\!\left(\frac{\sqrt{N_i'/N_i}}{1+\mu_i}\right)
 tH
 \operatorname{diag}\!\left(\frac{\sqrt{N_i'/N_i}}{1+\mu_i}\right)
\]
restricted to those coordinates. Consequently \(|Q'_{ij}|\le\beta/[(1-r)^2 n']\) and \(\|H'\|_2\le q/(1-r)^2<1\). The normalized expectation in (8) depends only on the symmetric covariance by the moment-generating function. Apply (1) at parameter 1 to \(D'Q'D'\), \(D'=\operatorname{diag}N'\), with constants uniform in all the perturbations. This gives simultaneous nonvanishing and a relative Gevrey expansion with the new exponential and determinant. It does not assert that the unshifted fixed-marker approximation (6) remains valid at linear deletion size.

## Scope checks

* In dimension one with \(H=1,\ t=1\), every odd \(n\) gives zero because the exponential contains no linear term. The uniform spectral gap matters.
* With \(N_i=1,\ H=hI\) and \(0<h<1\) fixed, \(T(1)=[(1-h)e^{h/2}]^n\). Here \(F(1)\) decays exponentially. The operator norm alone does not suffice for the leading equivalent.
* Nonnegative real or Hermitian covariance was never assumed. Nonzero singular values enter only in the outer bound. The singularity of \(1+y_i\) for the formal insertion never occurs in the actual integrand with admissible \(b\).
* Dense phases can create a trace norm of order \(\sqrt n\). The loss in the outer bound is absorbed by (5), so absolute summability of the infinite series of pairings would be an unnecessary extra hypothesis.
