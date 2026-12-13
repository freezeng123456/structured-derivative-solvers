# Semiseparable Gaussian moments | prior art and controls

Internal literature check, 13 December 2026. Let \(M_\alpha=\partial_x^\alpha e^{b^Tx+x^TKx/2}|_0\), \(K=K^T\), \(K_{ij}=u_i v_j\) for \(i<j\), \(d_i=K_{ii}\) arbitrary, \(N=|\alpha|\), \(m=|\operatorname{supp}\alpha|\). The specified generators are a subclass of order-one quasiseparability. Count arithmetic operations and stored scalars, assuming generators supplied.

**Assessment.** The scalar path interpretation and deletion identities have direct precedents. I found no published simultaneous all-pairs cost or floating-point guarantee for this precise repeated model. This search does not establish novelty.

## What already exists

* [Callan (2009), §3, Prop. 1](https://arxiv.org/pdf/0906.1317#page=5) gives the weighted Dyck path sum for centered squarefree inputs. Substitute row weights \(u_i/v_i\) and multiply by \(\prod_i v_i\), extending by polynomial identity across zeros. [Visontai (2011), Prop. 3.2, Eq. 5](https://dmtcs.episciences.org/articles/2965/download#page=4) gives a differential recurrence for the reversed constant-column family. His stability means complex zero avoidance. For loops, a horizontal step has weight \(b_i\). Opening at height \(h\) weighs \(u_i\), closing weighs \(h v_i\). This immediately gives \(O(N^2)\) time and \(O(N)\) space if copies within a site pair at \(u_i v_i\).
* [Yao, Miatto & Quesada (2024), Eqs. 45–53](https://arxiv.org/pdf/2209.06069v5#page=5) give the exact complex generating function, Hermite recurrence, repeated loop hafnian and differential. Repeat indices first, then set actual loop weights to \(b_i\). Distinct copies of site \(i\) pair at \(d_i\). Use Eq. 52 with the factorial normalization removed, since Eq. 53 in the arXiv text appears to duplicate one index. [Banchi, Quesada & Arrazola, Eq. A1](https://arxiv.org/pdf/2004.04770#page=10) give the ordinary hafnian deletion formula. Filling the full Hermite box of \(B=\prod_i(1+\alpha_i)\) states gives every deletion in \(O(mB)\) time and \(O(B)\) space.
* [Benth & Lavagnini, Thm. 4.5 and §5](https://arxiv.org/pdf/1906.11320#page=13) treat multitime polynomial correlators by conditional expectation. On the positive Markov cone take \(Y_i=b_i+u_i W_{v_i/u_i}+\epsilon_i\), with Brownian \(W\), decreasing nonnegative times and independent Gaussian noise of variance \(d_i-u_i v_i\ge0\). Integrate out the noise locally. For standardized neighboring states of correlation \(\rho\), conditioning multiplies degree-k Hermite coefficients by \(\rho^k\), by the Hermite generating function. Multiplication by the state is tridiagonal. The consequent \(O(N^2)\) time, \(O(N)\) space specialization is our accounting.
* [Bulmer et al., p. 2 and App. B](https://arxiv.org/pdf/2108.01622#page=2) use \(\prod_j(1+\eta_j)\) trace terms for multiplicities of chosen repeated pairs, up to \(2^{N/2}\) for even \(N\). This is a term count with polynomial work per term and polynomial streaming space. [Yang & Wang, Thm. 1](https://arxiv.org/pdf/2311.05355#page=5) give \(O(Nw2^w)\) time for bandwidth \(w\), with \(O(2^w)\) coefficients per layer. Dense examples have \(w=N-1\). [Oh & Lim, Lemma 7 and App. G](https://arxiv.org/pdf/2509.00746#page=16) require a globally low-rank symmetric completion before loop replacement. Even \(K_{ij}=\min(i,j)\) forces completion rank at least \(\lfloor m/2\rfloor\), by the invertible odd-row/even-column minor of that size. [Anwar (2026 preprint), Thm. 3.1](https://arxiv.org/pdf/2611.17812) uses related cut ranks for permanents.

## Derived comparison costs

Starting with \(p=1\), at each site take \(p_0=p,p_{-1}=0\), \(D=\partial_z\), \(c_i=d_i-u_i v_i\). Use
\[
p_{r+1}=(b_i+u_i z+v_iD)p_r+r c_i p_{r-1},\qquad p\gets p_{\alpha_i}.
\]
Indeed \(\sum_r p_r t^r/r!=e^{(b_i+u_i z)t+d_it^2/2}p_0(z+v_i t)\). The final constant is \(M_\alpha\). Cost is \(O(N^2)\) time, \(O(N)\) value space. This recurrence can cancel for negative \(c_i\).

A faster exact control for large repeats is available. Put \(H_s=e^{sD^2/2}\), \(P_r(y,c)=r![t^r]e^{yt+ct^2/2}\). By \(H_szH_{-s}=z+sD\), the site operator is
\[
H_{v_i/u_i}\ P_{\alpha_i}(b_i+u_i z,c_i)\ H_{-v_i/u_i}.
\]
Each heat map is one factorial-scaled correlation, the middle operation one multiplication. Its coefficient at \(z^k\) is \(\binom{\alpha_i}{k}u_i^k P_{\alpha_i-k}(b_i,c_i)\). For \(u_i=0\) use \(P_{\alpha_i}(b_i+v_iD,d_i)\) directly. Thus \(O(m\,\mathcal M(N))\) time, \(O(N)\) working space with a linear-space polynomial multiplier of cost \(\mathcal M(N)\). Adjacent heats combine to nonnegative differences on the Markov cone, with the initial heat acting on 1. Else severe cancellation is possible.

For independent symmetric parameters, \(\partial_{b_i} M=\alpha_i M_{\alpha-e_i}\), \(\partial_{K_{ij}}M=\alpha_i\alpha_j M_{\alpha-e_i-e_j}\) when \(i<j\), and \(\partial_{d_i}M=\binom{\alpha_i}2 M_{\alpha-2e_i}\). Negative indices give zero. A reverse sweep gives all structured derivatives in the value time with \(O(N^2)\) stored recurrence states or \(O(mN)\) site-boundary states for the fast transforms, recomputing local transforms. Independent off-diagonal derivatives need more information. Repeat the b-gradient sweep on each one-deletion problem to obtain all pairs in \(O(m\min\{N^2,m\mathcal M(N)\})\) time and reusable sweep storage plus \(O(m^2)\) output. These are upper bounds only. Include generator extraction, scaling and accuracy checks separately in practical tests.
