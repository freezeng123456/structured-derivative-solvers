# Independent internal audit of the signed jump comparison

Reviewed the frozen source identified by [FROZEN.sha256](FROZEN.sha256), [Hermite.md](Hermite.md) and [Growing.md](../Growing.md). No hidden input, measured result or external review was used. All claims below concern the promised inputs. Write \(M=2^E, h=M^{-1/2}\) as in the protocol. The symbol \(M\) in Growing.md has a different meaning.

**Finding.** The four formulas enclose the requested log outputs on this class, conditional on ordinary Arb enclosure semantics and finite outputs. I found no missing marker, factorial or sign. Two supplementary estimates are needed to apply the existing notes directly to the code. The phase error is absolute with an external marker. The Taylor and reference tail requires a slightly finer bound than the factor two per interaction used in Hermite.md. Both estimates follow below. The performance test is conditional on the per-call precision checks. I do not claim a uniform finite-precision success theorem.

## Phase with an external marker

Let \(s\) denote the marker, \(B\) the covariance in Growing.md, \(H=H_0\), and \(\tau=(K^2/\delta^3)\sum_i 1/N_i\). In the centered coordinates the full integrand is the Gaussian density times \(e^{is\cdot\theta} e^H\). Replace only the last factor by its cubic Taylor polynomial. Call the resulting integral over the full Gaussian space \(P_s\). The absolute error satisfies

\[
 |I_s-P_s|\le (5000\tau)^2.
\]

Indeed the extra factor has modulus one on the real domain. Every central absolute-remainder and tail inequality in Growing.md §§3–4 then uses the unmarked \(H\). In particular \(\|H\|_8\le32\cdot2^{3/2}\sqrt\tau\), so the integrated central remainder is at most \(e^\tau 32^4 2^6\tau^2/24\). Both tail estimates are unchanged. The unmarked positivity conclusion from (2) cannot be transferred by that argument.

The contract gives \(\delta\ge0.93\), \(K\le2.32\). In the singleton reserve, the combined effect of either sign of \(q_i\) costs at most \(N_i/16\), and negative interactions cost at most \(3/16\) plus the centering adjustment \(|u_i|\le3h/32\). In the fourth-moment row bound, \(c_i\le17N_i/16+3h/32\), the quadratic cost is at most \(N_i/2\), and the interactions cost at most \(3M/4\). Hence \(\tau\le41/M\). For every listed marker, \(s^\top B^{-1}s\le\|s\|_1^2/(0.93M)\le4/0.93\). With \(a=32\cdot2^{3/2}\sqrt\tau\),

\[
 |I_s-e^{-s^\top B^{-1}s/2}|
 \le (5000\tau)^2 + a+a^2/2+a^3/6 < 10^{-8}.
\]

Thus \(I_s>0.11\) even at maximum shift. The entire exact analytic interval around \(P_s\) also lies above 0.11. Its half-width after taking logs is at most \((5000\tau)^2/0.11\), below 0.15 percent of the stricter \(2^{-b-4}\) at \(b=E+20\). Rounding is a separate charge. For unrestricted markers, this positivity estimate need not hold.

For the coefficient calculation, set \(y=s+\sum_{j\in T}a_j\) for a multiset \(T\), \(D=y^\top B^{-1}y/2\), \(X=y^\top B^{-1}N-D\), \(R=N^\top B^{-1}N/2\), and \(L=\sum_j\lambda_j\). Its generating function after factoring out \(v^{|T|}\prod_j\lambda_j^{k_j}/k_j!\) is

\[
 (1-v)^{-d/2} \exp\left[-vL-
 \frac{(y-vN)^\top B^{-1}(y-vN)}{2(1-v)}\right].
\]

The logarithm starts at \(-D\) with coefficients \(A_1=d/2-L+X\), \(A_2=d/4+X-R\) and \(A_3=d/6+X-R\). Exponentiation gives \(1,A_1,A_2+A_1^2/2,A_3+A_1A_2+A_1^3/6\) after the constant exponential. These are exactly the terms retained up to \(3-|T|\) in phase.py lines 50–66. Lines 38–42 divide equal pairs by two and equal triples by six. Gram indices \(m,m+1\) are zero and \(N\), respectively. The positive sign of the cross term with \(N\) follows from \(y-vN\). The error ball is added before the log and checked for positivity. The common prefactor contains \(\sum_i\log(N_i!)\) for every marker.

## The two coefficient-series methods

For \(H_n=[z^n]\exp(cz+qz^2)\), let \(P_n(v)=n!H_n/c^n=\sum_j(n)_{2j}v^j/j!\), where the factorial is falling and \(v=q/c^2\). If \(J_n\) is symmetric tridiagonal with zero diagonal and off-diagonals \(\sqrt1,\ldots,\sqrt{n-1}\), the continuant recurrence gives \(P_n(v)=\det(I-\sqrt{-2v}J_n)\). Its eigenvalues occur in opposite pairs and have absolute value below \(2\sqrt n\) by the row sums. Consequently every zero of \(P_n\) has modulus above \(1/(8n)\). With \(r=8n|v|<1/3\), omitting terms after degree \(j\) in \(\log P_n\) costs at most \(nr^{j+1}/(1-r)\), by the root factorization. The strict ratio bound holds even at the largest quadratic coefficient because \(n\le N_i\) and \(c_i>0.93N_i\).

For \(D=v\partial_v\), \(DP_n=v(n-2D)(n-1-2D)P_n\). Dividing by \(nP_n\) and writing \(g=D\log P_n/n\) produces the recurrence in taylor.py lines 20–32. The convolution pairs are doubled except for the center index at odd order. The loop maintains the first omitted degree in the error bound. The reference instead divides the reversed polynomials after multiplying the numerator by \(v^j\), recovering the reversed degree-\(j\) truncation of \(DP_n/P_n\). The reversed denominator is monic, so integer Euclidean division is exact for these quotient coefficients. Dividing termwise by the degree and evaluating by Horner recovers the log. The radius \(2nr^{j+1}\) covers the tail. Both methods include a residual even at a stopping comparison too close to distinguish.

**Shared tail.** For any marker, factor out \(\prod_i H_{N_i-s_i}\). Each additional interaction contributes at most \((1+2/M)^{2/h}\le e^{4h}\) to the absolute coefficient ratio by (1) of Hermite.md. An infeasible shift has ratio zero. With \(Y=e^{4h}\sum_j |w_j|\le (3/2)3/(64M)\), the omitted counts obey

\[
 e^Y-1-Y\le Y^2 e^Y/2 < 1/(256 M^2).
\]

For example \(e^Y<1.1\) suffices. This proves the exact radius used by both codes. Replacing \(e^{4h}\) by two in this calculation would give an insufficient bound. For a single further interaction the shift is always feasible, and both methods take the ratio at \(N-s-a_j\) against \(N-s\), including when \(s=a_j\). Taylor skips only coordinates with zero additional shift. Both logged corrections stay positive in exact arithmetic. Their common truncation and factorial conventions mean agreement between them alone is weak evidence for these steps.

## Short Hermite control

I checked the contraction, centered residual, variable-shift Taylor expansion and conversion to the code. The ratio recurrence denominator exceeds \(0.8N\), with derivative modulus at most \(1/(16\cdot0.8^2)<0.1\). The contraction propagation with \(|t_m-t_{m-1}|\le1.25/N\) gives (1) of Hermite.md. Differentiating \(S,K,U\) by \((2y-1)^{-1}\partial_y\) yields the displayed coefficient table for \(L_1,L_2\). Both symbolic rows give zero residual in degrees 0, 1 and 2. The exponent bound for \(L_1\) is \(0.2+2(0.125)+2/32<\log2\), so both reciprocal bounds needed in the propagation hold. Cauchy's remainder constant is below 68. The defect propagation gives \(136/(1-0.18)<166\), hence the log sum is within \(400/N^2\).

In the shifted formula, \(V'=B\), \(VB'=C\), \(VC'=T\). Differentiation gives the three stated remainder bounds. At \(s=2/h\), the sum of the three Taylor remainder majorants is below \(13.24h^3\). The first-order linear-rate perturbation adds \(-u+us/V\) with error at most \(h^3/2\). For \(v\le4/h\), the error in (4) is at most \(10h^2\). The log-series remainder is bounded by \(25h^2/[2(1-5h)]\), giving the advertised \(23h^2\) per ratio. Summing gives \(46h\). The endpoint approximation and omission of the small-marker overlap cost at most \(2h+5h\) more. The signed one-count log correction then has absolute error below \(3h^3\), besides the \(2h^4\) count remainder. The complete bound \(6(14.5h^3+405h^4)+3h^3+2h^4<128h^3\) is sufficient. The implementation adds the symmetric overlap once per target marker, including a single diagonal contribution. The analytic radius in line 62 is exactly \(2^{7-3E/2}\). The code checks the total log radius.

## Arithmetic, scoring and a separate diagnostic

Arb includes rounding in the returned balls. The cubic evaluation subtracts terms of order \(M^3\). Its precision choice provides extra bits to absorb this cancellation. No uniform rounding theorem follows just from the guard count. The frozen driver calls phase setup immediately before evaluation, preserving the global precision setting. A reused setup outside this harness would need its precision restored after calling another solver. Only hermite.py enforces a final radius internally. The driver scores first calls at \(2^{-b-2}\) and checks only overlap for warm repeats. It charges setup on each invocation. Process RSS includes the interpreter and validation, so it cannot isolate algorithm workspace. These are comparisons of arbitrary-precision ball methods. They provide no binary64 stability result.

[The independent spot check](audit_spot.py) expands **all** nonlinear terms, including both quadratic terms and repeated mixed labels, through total count three for two deterministic tiny-quadratic examples. These inputs satisfy Hermite.md but lie outside the narrower timing protocol. For \(|q_i|=1/M\), \(N_i/c_i\le1+1/M\). After removing \(\prod_i c_i^{N_i}\), a shift \(s\) contributes \(\prod_i(N_i)_{s_i}/c_i^{s_i}\). The marker costs at most \(e^{2h}<2\), and the sum of the five absolute rates inflated by \(e^{2h}\) is less than \(4.1/M\). Counts at least four cost at most \(2(4.1/M)^4e^{4.1/M}/24<30/M^4\). For the retained shifts, \(s_i\le8/h\). The script evaluates \(\log((N_i)_{s_i}/c_i^{s_i})\) by exact integer power sums through degree ten in \(j/N_i\). The omitted log tail is below \((8/h)(8h)^{11}/(1-8h)<M^{-4}\). This check uses neither log gamma nor the common first-count omission. Its only shared numerical dependency is Arb.

All four methods contained that separate enclosure on 16 outputs at \(E=72,120\). At \(E=72\) and extremal signed quadratics, all eight additional outputs overlapped pairwise. This last check does not supply an independent reference. All were within the stricter \(2^{-b-4}\) radius. The [local log](audit_spot.log) records these development diagnostics. No solver, proof, protocol or frozen hash was changed.
