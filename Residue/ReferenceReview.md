# Internal review of the derivative reference

Scope is [Protocol.md](Protocol.md), with positive dyadic inputs and active degrees at least 16. I checked [reference.py](reference.py) and the comparison in [race.py](race.py). No held-out inputs were used.

**Integer computation.** Multiply each singleton and edge endpoint by the common binary denominator \(q\), hence each diagonal by \(q^2\). The specified input bounds make the intermediate multiplication by \(q\) exact in binary64. The derivative scales by \(q^{|\alpha|}\). On the open-endpoint polynomial \(p(z)\), the local exponential generating function is
\[
T(x)p=e^{(b+uz)x+dx^2/2}p(z+vx).
\]
It satisfies \(\partial_x T=(b+uz+v\partial_z+(d-uv)x)T\), giving the implemented recurrence. The adjoint for \(\langle z^j,z^k\rangle=j!\delta_{jk}\) interchanges \(u,v\). The constant term after all steps gives the unnormalized derivative. Singleton and loop insertions lower the local degree by one and two with multipliers \(b\alpha_i\) and \(d\binom{\alpha_i}2\). The change in mean cut size is outgoing minus incoming. Their sum is the degree minus singletons and twice loops. These identities give both remaining gradients.

**Fourier enclosure.** Use the rates of [Control.md](Control.md), \(a_i=u_it_i,\ c_i=v_it_i,\ w_i=\sum_{j\ne i}\lambda_{ij}\). The floating tilt may be any positive vector, imported as exact binary64 values into Arb. For each probability at \(\alpha-\delta\) the relevant shifts have \(0\le\delta_i\le2\). A period alias requires some \(D_i\le\alpha_i-P_i\) or \(D_i\ge\alpha_i+P_i-2\). For \(m=E D_i\), \(\log E e^{tD_i}\le m(e^{2t}-1)/2\) by convexity, including negative \(t\). The checked deviances therefore bound aliases by \(2ne^{-H}\).

Outside the retained windows around 0 and \(\pi\), one loop cost exceeds \(H\). The revised cutoff explicitly requires the first omitted cost to exceed \(H\), avoiding an inconclusive Arb comparison. Mixed windows have an edge cost at least \(\lambda_{ij}(1+\cos 1)>H\). Together these discarded points cost at most \(e^{-H}\) after grid normalization.

On a common sign window write \(e^{i\theta_i}=\sigma(1+g_i)\), \(g_i=e^{i\phi_i}-1\). The base phase includes \(\sigma^{|\alpha|}\), and a shift multiplies by \(\sigma^{\delta_i}(1+g_i)^{\delta_i}\). The local matrix entry is
\[
h![x^hy^k]e^{xy}\left\langle e^{(c_ix+a_iy)g_i}\right\rangle ,
\]
where brackets include the local phase, singleton, loop, linear edge factor and shift. Conjugate grid points give the real moments. Differentiating with \(\partial_x-(c_i/a_i)\partial_y\) gives the implemented row recurrence. Matrix products pair each open endpoint once and expand \(\exp(\sum_{i<j}\lambda_{ij}g_i g_j)\).

An omitted cut requires at least \(L+1\) edges in this expansion. Inflate absolute edge weights by \(1+\eta\). Since
\[
\sum_{i<j}\lambda_{ij}|g_i g_j|
\le\sum_i w_i(1-\cos\phi_i),
\qquad \eta w_i\le 2\mu_i(1+\cos\phi_i),
\]
the inflated sum times local moduli is at most one. Thus the omitted terms cost at most \((1+\eta)^{-L-1}<e^{-H}\) on the union of both windows. The combined absolute probability allowance \((2n+2)e^{-H}\) follows. Poisson size bias gives the shifted ratios. Reconstruction includes \(\sum_i\log(\alpha_i!)\).

**Checks.** On demo, all 17 intervals overlapped an independent integer recursion pairing the first remaining occurrence with a singleton or any other occurrence. On demo_large at site 2, all 216 entries for \(h,k\le5\), both signs and three shifts overlapped direct two-sided grid sums with explicit factorial coefficients. The log radius was below \(1.8\,10^{-30}\) and active relative radii below \(3.6\,10^{-30}\). Run with assertions enabled. The comparison reconstructs each log word from binary64 separately. A result within oracle uncertainty of the pass threshold requires a tighter enclosure.
