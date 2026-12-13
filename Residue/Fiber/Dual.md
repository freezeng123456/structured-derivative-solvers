# Dual Fourier bound for a tilted Poisson fiber

Internal derivation and review, 13 December 2026. Let \(A\) be fixed, nonnegative integral, rank \(q\), with \(m\) nonzero columns. Let \(X_j\) be independent Poisson variables of means \(\lambda_j>0\). Suppose \(\beta\) is integral and \(\|A\lambda-\beta\|_1\le B_0\), with \(B_0\) fixed. Constants below depend only on \(A,B_0\).

**Claim.** For integer \(h\) sufficiently large a deterministic approximation to \(P=\Pr(AX=\beta)\) has relative error \(O(e^{-ch})\) on positive inputs and detects zeros exactly. It uses \(O(h^q)\) frequencies and \(O(h^q\log(2+h))\) arithmetic operations, with integer indexing, exact support decisions and elementary functions counted separately. The absolute mass of the retained Fourier terms, after filtering the low counts as below, is \(O(P)\). This last bound controls the outer sum. It does not certify a machine implementation.

## Coordinates and a fixed gap

Check \(\beta\in\operatorname{im} A\) first, returning zero on failure. Keep \(q\) independent rows of \(A,\beta\), using the same names. No column becomes zero. Choose \(q\) independent columns \(B\) greedily in decreasing order of mean. Write
\[
 C=\Delta B^{-1}A,\qquad \tau=\Delta B^{-1}\beta
\]
for a fixed common multiple \(\Delta\) of the nonzero absolute maximal minors. Write \(p_i\) for the mean of pivot \(i\). Pivot columns are \(\Delta e_i\), and \(C_{ij}\ne0\) implies \(\lambda_j\le p_i\) by greediness.

Here is a useful effective bound. For any signs on columns of \(A\), any coordinatewise minimal nonnegative integer solution to the signed equation with right side \(b\) has norm at most \(K_A(1+\|b\|_\infty)\) in maximum norm. Append \(-b\) and a final coordinate 1. The resulting nonnegative kernel vector is indecomposable, since in a decomposition one summand has final coordinate 1. Any nonnegative kernel vector is a sum of at most \(m+1\) nonnegative multiples of primitive rays. Repeatedly choose a minimal nonempty support in the current support and subtract the largest possible multiple, removing at least one coordinate. On a minimal support the kernel is one-dimensional by perturbation. Signed minors thus give primitive entries bounded by \(q!\max(1,\|A\|_{\max})^q(1+\|b\|_\infty)\), since only one column depends on \(b\). A multiplier at least 1 forces equality to that ray by indecomposability. Otherwise sum the bounds. Zero columns in the appended matrix give unit rays.

Set \(s_0=1\). For \(s=s_i\), put
\[
 D(s)=\left\lceil K_A(1+B_0+(1+s)\|A\mathbf1\|_\infty)\right\rceil .
\]
Take \(s_{i+1}>(D(s_i)+2+m\max(1,\Delta,\|C\|_{\max}))^2\), using the maximum over all bases. Among \(m+1\) disjoint open gaps one is empty of means. Use this gap \((s,s')\) to split low indices \(T=\{j:\lambda_j\le s\}\) and high indices \(S=\{j:\lambda_j\ge s'\}\). All cutoffs are fixed constants. Let \(r=\operatorname{rank} A_S\). The last \(q-r\) rows of \(C_S\) vanish. Superscript \(+\) denotes the first \(r\) rows, and \(-\) the others.

## Signed completions and the probability scale

For \(z\ge0\) integral on \(T\), call \(z\) compatible when
\[
 \tau^-=(C_Tz)^-,\qquad \tau^+-(C_Tz)^+\in C_S^+\mathbb Z^S .
\]
The lattice contains \(\Delta\mathbb Z^r\), so membership uses only residues modulo \(\Delta\). Compatibility allows **signed** high counts. Given a signed completion \(x\), reduce \((x-\lfloor\lambda_S\rfloor,z)\) in its orthant to a coordinatewise minimal absolute vector solving the same equation with right side \(\beta-A_S\lfloor\lambda_S\rfloor\). The displayed bound gives a vector of norm at most \(D(s)\), with low part \(z'\le z\). Restoring the floors gives nonnegative high counts by the gap. Thus some compatible vector exists exactly when the fiber is feasible, detectable by checking \(0\le z_j\le D(s)\).

For a feasible fiber define
\[
 M=\max_{\text{feasible }(x,z)}\prod_{j:\lambda_j<1}\lambda_j^{z_j},
 \qquad W=\prod_{i=1}^r p_i^{-1/2}.
\]
Every compatible \(z\) has rare product at most \(M\), by reduction. Write \(g_j=\mathbf1^Ta_j>0\), \(g(z)=\sum_{j\in T}g_jz_j\), and \(p_T(z)=\Pr(X_T=z)\). Then
\[
 \sum_{\text{compatible }z} e^{g(z)}p_T(z)
 \le M\exp\!\left(\sum_{j\in T}e^{g_j}\max(1,\lambda_j)\right)=O(M).
\]
In particular the compatible tail above grade \(h\) costs \(O(Me^{-h})\).

The high probability of any one output is \(O(W)\) by conditioning on the nonpivots and bounding the independent pivot masses. Also \(P\ge cMW\). To see this, reduce a feasible maximizer of \(M\) as above. Its low probability is at least \(cM\), since all counts are bounded and means in \([1,s]\) are harmless. For every nonpivot high column \(j\), add \(t_j(\Delta e_j-\sum_{i\le r} C_{ij}e_{\mathrm{pivot}(i)})\) in count space, independently for \(0\le t_j\le\lfloor\sqrt{\lambda_j}\rfloor\). All high coordinates stay nonnegative and within \(O(\sqrt{\lambda_j})\) of their respective means by the gap and pivot ordering. Each such Poisson mass is \(\gtrsim\lambda_j^{-1/2}\) by Stirling, and the distinct choices cancel all nonpivot factors. This proves \(P\asymp MW\).

## Fourier estimate on high coordinates

For a compatible \(z\) of grade at most \(h\) put \(u=\tau^+-(C_Tz)^+\), \(Y=C_S^+ X_S\), \(\mu=E Y\). Then \(|u_i-\mu_i|\le K h\) with \(K\) fixed. For each high row choose
\[
 L_i=\left\lceil K'(h+\sqrt{h p_i})\right\rceil,\qquad N_i=\Delta L_i
\]
with \(K'>2K+2\). The inverse finite Fourier average over \(0\le k_i<N_i\) at \(\theta_i=2\pi k_i/N_i\), with integrand
\[
 \Phi(\theta)e^{-i\theta\cdot u},
 \qquad \Phi(\theta)=\exp\sum_{j\in S}\lambda_j\big(e^{i\theta\cdot C_j^+}-1\big),
\]
equals \(\Pr(Y\equiv u\bmod N)\).

**Aliases.** Split the high counts into two independent halves. Each half has point masses \(O(W)\) in output coordinates. For row \(i\) its centered log moment generating function is \(O(p_i t^2)\) for \(|t|\le c_0\), by the pivot ordering and bounded entries. At a specified output \(y\) at least one half must deviate in that row by \(|y_i-\mu_i|/2\). Use its Chernoff bound and the other half's point bound. This gives
\[
 \Pr(Y=y)\le C W\exp\{-c\min((y_i-\mu_i)^2/p_i,|y_i-\mu_i|)\}.
\]
For \(y=u+N\ell\), choose a row attaining \(\|\ell\|_\infty\). All nonzero aliases sum to \(O(W e^{-ch})\) by summing \(\exp(-c h\|\ell\|_\infty)\).

**Frequency truncation.** Keep \(\operatorname{dist}(k_i,L_i\mathbb Z)\le D_0h\) in each coordinate with fixed \(D_0>2K'+2\). The pivot factors give
\[
 |\Phi|\le\prod_{i\le r}\exp(-8p_i\,\operatorname{dist}(k_i,L_i\mathbb Z)^2/L_i^2).
\]
Each one-dimensional average of the bound is \(O(1/L_i+1/\sqrt{p_i})=O(1/\sqrt{p_i})\), also with half the exponent. An omitted coordinate requires \(L_i>2D_0h\), hence \(p_i>h\) and \(L_i=O(\sqrt{hp_i})\). Half its exponent gives \(e^{-ch}\), so the discarded average is \(O(W e^{-ch})\). The retained average of absolute values is \(O(W)\).

Every retained block is invariant under translation by \(L_i\). Summing all \(\Delta\) translates in each row kills every high-count monomial with \(C_S^+x\not\equiv u\bmod\Delta\). Thus an incompatible high target contributes exactly zero in exact arithmetic whenever the low rows agree. The explicit compatibility filter below avoids relying on cancellation of these terms. It also eliminates the need for Fourier periods on the low rows.

Multiplying the two errors by compatible low mass \(O(M)\), and using the point bound \(O(W)\) for the omitted low tail, proves the claim. Empty high or low sets use empty products. All shifts \(\beta-a_j\) use the same means and grids after enlarging \(B_0\). Each target needs its own support filter and relative lower bound.

## Cost, conditioning and implementation limits

Aggregate the low probabilities by \(v=C_Tz\). Write \(\ell(v)=\mathbf1^TBv/\Delta\), so \(\ell(C_j)=g_j\). For \(w_v=\Pr(C_TX_T=v)\) use
\[
 w_0=e^{-\sum_{j\in T}\lambda_j},\qquad
 \ell(v)w_v=\sum_{j\in T} g_j\lambda_j w_{v-C_j}
 \quad(1\le\ell(v)\le h).
\]
This follows by removing one count. Grade zero has only the origin in the support, and all reachable vectors through grade \(h\) lie in \(\|v\|_\infty\le h\|C\|_{\max}\). Bucket integral grades, treating absent entries as zero. This positive recurrence costs \(O(h^q)\). Filter by \(v^-=\tau^-\) and \(\tau^+-v^+\in C_S^+\mathbb Z^S\). The kept coefficients have total mass \(O(M)\). They are nonempty exactly on feasible targets for sufficiently large \(h\), by the bounded witness above.

The remaining low transform is \(\sum_v w_v e^{i\theta\cdot v^+}\) on \(O(1)\) products of consecutive blocks of lengths \(O(h)\). In each coordinate use \(2kv=k^2+v^2-(k-v)^2\) after moving the block start into a unit phase. This is a convolution on intervals of length \(O(h)\), computed with zero padding by an FFT. The separable transforms cost \(O(h^r\log(2+h))\), with \(O(h^q)\) total storage. Direct summation also gives a polynomial bit algorithm. The outer sum after multiplication by \(\Phi e^{-i\theta\cdot\tau^+}\) and division by \(\prod N_i\) has absolute term mass \(O(MW)\), even if expanded over filtered \(v\). Without the filter, impossible low counts can dwarf \(M\).

These estimates assume exact elementary evaluations. For large means, let \(n_j=\lfloor\lambda_j\rfloor\), and reduce \(t_j=\theta\cdot C_j^+\) modulo \(2\pi\) into \([-\pi,\pi]\) using rational frequency arithmetic. Evaluate the high exponent with real part \(-2\sum_j\lambda_j\sin^2(t_j/2)\) and phase
\[
 \sum_{j\in S}\{\lambda_j(\sin t_j-t_j)+(\lambda_j-n_j)t_j\}
 -\theta\cdot(\tau^+-C_S^+n).
\]
The integer shift makes this exact modulo \(2\pi\). Small \(\sin t-t\) requires a stable series. This rearrangement does not cover errors in the input tilt, phase evaluation, scaling or FFT. The positive-fiber bit proof and the scaling back to coefficient derivatives are separate in [BitReview.md](BitReview.md).
