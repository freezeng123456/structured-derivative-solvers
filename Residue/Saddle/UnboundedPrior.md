# What the explicit-graph algorithms already imply

Private internal literature comparison, 13 December 2026. The references below are to PDF pages. I checked the statements and reductions, without independently validating each cited proof. Yin–Zhang and Yi are 2026 preprints.

**Finding.** For expanded hypergraphs of fixed rank, the small incident-activity regime already admits a deterministic approximation scheme for heterogeneous complex activities by an elementary consequence of Yin–Zhang. The complex deduction below is ours. I found no public theorem that also handles a growing number of types with individually binary multiplicities in time polynomial in their bit lengths. An independent issue is the dependence on hyperedge size. These search findings do not establish priority.

## Normalization and the exact reduction

Let `N_i` count distinct vertices of type `i`. Give every subset of composition `a` common weight
\[
 w_e=-a!x_a/N^a,\qquad p_a=|a|\ge2.
\]
Weights of larger-than-available compositions can be dropped. Write \(M=\sum_a\prod_i\binom{N_i}{a_i}\) for the number of actual hyperedges. The matching sum, including the empty matching, equals
\[
 Z=N![z^N]\exp(\textstyle\sum_i z_i-\sum_a x_a(z/N)^a).
\]
Indeed a list of type counts \(m_a\) gives \(\prod_i(N_i)_{\sum_a m_a a_i}/\prod_a(m_a!(a!)^{m_a})\) matchings, using falling factorials. The conflict graph has one vertex per **actual** edge and adjacency on nonempty intersection. Its independence polynomial with activities \(w_e\) is exactly \(Z\). Distinct copies of one composition can occur in the same matching, so replacing this graph by a single vertex for each composition generally changes the answer.

For fixed \(q=1+s>1\) and \(R>1\), the type promise implies the physical incidence bound
\[
 \sum_{e\ni v}|w_e|q^{|e|}\le\sum_a a_i|x_a|q^{p_a}/N_i\le s/R
 \qquad(v\text{ of type }i).
\]
This follows by rooting the unordered choices at \(v\) and bounding the remaining falling factorials by powers. [Bissacot, Fernández and Procacci, Thm. 2.4, p. 9](https://arxiv.org/pdf/1002.3261#page=9), with site parameters \(\log q\), gives the needed zero-free polydisc for every fixed \(1<R_0<R\), by telescoping their one-site logs. For arbitrary fixed rank \(D\), incident mass below \((D-1)^{D-1}/D^D\) with fixed slack suffices by taking \(q=D/(D-1)\). This input does not require any saddle approximation.

## What Yin–Zhang give directly

[Yin and Zhang, Thm. 3 and (2.1), p. 4](https://arxiv.org/pdf/2611.41741#page=4) allow nonnegative site-dependent probabilities. On the conflict graph take probabilities \((1,\lambda_e)/(1+\lambda_e)\) and forbid two occupied spins across each edge. The output is the independence polynomial divided by \(\prod_e(1+\lambda_e)\). Their hypothesis is exactly
\[
 \lambda_e\ge0,\qquad
 \max_e\sum_{f\sim e}\frac{\lambda_f}{1+\lambda_f}\le 1/100.
\]
Their [bit implementation, p. 11](https://arxiv.org/pdf/2611.41741#page=11) gives polynomial bit cost for rational data. [Thms. 1–2, p. 2](https://arxiv.org/pdf/2611.41741#page=2) address a common nonnegative fugacity and a common nonnegative ordinary matching activity respectively. The latter gives a quasipolynomial bound at fixed positive activity. Thm. 3 is the stronger starting point here. Their [Prop. 4 and Lemma 5, pp. 6–8](https://arxiv.org/pdf/2611.41741#page=6) already use deterministic compression of sums of products along deletion histories by conditional inner products. Any adaptation of that compression should credit them.

## A short complex consequence for explicit graphs

Consider any explicit conflict graph with \(M\ge1\) vertices, rational complex activities \(w_e\), and the promises
\[
 Z(u)\ne0\quad (|u_e|\le R_0|w_e|),\qquad
 \max_e\sum_{f\sim e}|w_f|\le B,
\]
for fixed \(R_0>1\) and finite \(B\). Here \(Z(u)\) is its multivariate independence polynomial. These promises imply a deterministic relative FPTAS in the explicit bit length and \(1/\epsilon\). For the hypergraph bound above one can take \(B=Ds/(Rq^2)\) if all edges have size at most \(D\). The proof uses two elementary interpolations.

1. Write \(w_e=a_e+i b_e\) and
   \[
   \lambda_e(u)=(1+u^2)(|a_e|+|b_e|)+a_e+u b_e.
   \]
   For \(0\le u\le1\) these are between zero and \(5|w_e|\), and \(\lambda_e(i)=w_e\). Choose a fixed rational \(0<c\le1/[1000(1+B)]\). For \(0\le t\le c\), Thm. 3 computes \(F_t(u)=M^{-1}\log Z(t\lambda(u))\) on that real interval to inverse-polynomial absolute error from sufficiently accurate positive relative estimates. The known normalization is restored by summing real logs. For \(|u|\le16\) we have \(|\lambda_e(u)|\le400|w_e|\). Thus \(F_t\) is analytic there and \(|F_t|\le\log 2\). To see the bound, fix \(u\) and factor the degree-at-most-\(M\) polynomial \(Z(vt\lambda(u))\) in \(v\). It has constant one and no root for \(|v|\le2\). Its log at \(v=1\) is the sum of the Taylor logs of the factors. This selects the same branch as the real oracle.
2. Interpolate \(F_t\) at the \(k+1\) points \(j/k\), \(0\le j\le k\), and evaluate at \(i\). The sum of absolute Lagrange weights is at most \((2k)^k 2^k/k!\le(4e)^k\). The Taylor polynomial through degree \(k\) differs from \(F_t\) by at most \((\log 2)16^{-k}/15\) on the unit disc. Interpolation reproduces this polynomial, so the error at \(i\) is at most
   \[
   (1+(4e)^k)(\log 2)16^{-k}/15+(4e)^k\xi
   \]
   for node error \(\xi\). Since \(4e<16\), taking \(k=O(\log(1/\eta))\) and \(\xi=\eta^{O(1)}\) gives an oracle for \(f(t)=M^{-1}\log Z(tw)\) to absolute error \(\eta\) throughout \([0,c]\).
3. On \(|t|\le(1+R_0)/2\), the same root argument bounds \(|f|\) by \(-\log(1-(1+R_0)/(2R_0))\). Apply [Yin–Zhang, Lemma 7, p. 11](https://arxiv.org/pdf/2611.41741#page=11) along \([0,1]\) to obtain \(f(1)\) to absolute error \(\epsilon/(4M)\). This costs logarithmically many oracle calls at inverse-polynomial tolerances. Their rational grids and the grid above give polynomial bit-length interpolation weights. Fixed rational lower bounds on all margins suffice. Multiplication by \(M\), exponentiation and rounding yield modulus-relative error at most \(\epsilon\) for \(0<\epsilon<1\). The bounded normalized logs keep the output bit cost polynomial in \(M\) and the requested precision.

This deduction also handles growing rank if the bound \(B\) remains fixed. It applies to arbitrary explicit graph independence polynomials under these promises. Complex activities by themselves would therefore be a weak novelty claim.

## Two separate size obstructions

* **Multiplicity.** A single color of size \(N=2^b\) with \(x_2=\gamma N\), \(2|\gamma|q^2<s/R\), has \(\binom N2\) actual edges of weight \(-2\gamma/N\). The explicit input is exponential in \(b\). A single type vertex would omit all matchings of size greater than one. An explicit-graph relative FPTAS has no automatic bit-polynomial guarantee for this encoding. This example isolates a reduction cost, not a lower bound on solving the instance.
* **Rank.** On \(D\) separate vertices take a single edge containing all of them and attach one private pendant pair at each vertex. Give each pair weight \(s/(4Rq^2)\), and the long edge a positive weight at most \(s/(4Rq^D)\). The incidence promise holds with slack. The sum over neighbors of the long edge is \(Ds/(4Rq^2)\). Each pendant edge conflicts only with the long edge. Hence the fixed-\(B\) reduction does not follow from the incidence promise for growing rank, even on explicit hypergraphs. This example concerns the bound used by the reduction, with no implication of hardness.

If the number of types is fixed, [Barvinok, Lemma 2.1, p. 5](https://arxiv.org/pdf/1806.07404#page=5) already suffices with the counting formula above. Use a radial marker per edge and keep \(O(\log((\sum_iN_i)/\epsilon))\) degrees of the logarithm. Enumeration of type counts is polynomial in this cutoff for fixed type count. With fixed \(q>1\), the incidence promise forces each nonzero input degree to be polynomial in the binary input length, since \(q^{p_a}\le sN_i/(R a_i|x_a|)\) whenever \(a_i>0\). Thus evaluating the needed falling factorials has polynomial bit cost at fixed type count. This observation also applies with individually binary multiplicities. A substantive additional claim must handle a growing number of types or prove a stronger error guarantee.

## Related primary results

* [Harvey, Srivastava and Vondrák, Thm. 1.1, PDF p. 3](https://arxiv.org/pdf/1608.02282#page=3) directly treat complex heterogeneous activities in the Shearer region with slack \(\alpha\). Their exponent is \(O(\log\Delta/\sqrt\alpha)\) in terms of maximum graph degree, so fixed slack alone does not give a degree-independent FPTAS from that theorem.
* [Song, Yin and Zhao, Thm. 1.2, p. 3](https://arxiv.org/pdf/1503.05812#page=3) obtain an FPTAS for a common positive hypermatching activity below the tree threshold with fixed degree and rank. [Bezáková, Galanis, Goldberg and Štefankovič, Thm. 5, PDF p. 4](https://arxiv.org/pdf/1807.04930#page=4) allow a common complex activity off the negative real axis on ordinary graphs of bounded connective constant with fixed profile. Neither complexity statement is expressed in binary class sizes.
* [Yi, Thm. 1.1, p. 2](https://arxiv.org/pdf/2609.04079#page=2) handles explicit matrices for dense positive perfect matchings with weights bounded away from zero on the support. [Bulmer et al., pp. 2 and 8–9](https://arxiv.org/pdf/2108.01622#page=2) exploit repeated pairings for exact loop hafnians. Their enumeration contains a product of one plus the pair multiplicities. See also the [earlier comparison](BlowupPrior.md) for the dilute pair residual.

For the derivative interpretation, nonzero linear coefficients \(c_i\) and raw higher coefficients \(w_a\) give \(c^N Z\) at \(x_a=-w_a(N/c)^a\). A raw coefficient derivative shifts the requested target to \(N-a\) and contributes the falling factorial \((N)_a\), with exact zero for infeasible shifts. The incidence bound descends because each nonzero row contribution is proportional to \(N^{a-e_i}\). This transfer follows algebraically once the matching sum can be computed. None of the complexity statements certifies ordinary floating-point accuracy or a speedup at practical tolerances.
