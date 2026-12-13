# Relative weighted lattice counts and nearby algorithms

Private literature comparison, 13 December 2026. The question is the deterministic polynomial **bit** cost in \(b\) and binary input length of relative error \(2^{-b}\) for products of multinomial and reciprocal factorial terms on a bounded rational polytope in fixed dimension. See [the precise proposed statement](Weighted.md). Empty sums are recognized exactly and the answer uses a binary exponent.

**Assessment.** No full match located. The closest direct precedent is [Chen, Ma, Mao and Zhang, v3, Appendix A](https://arxiv.org/pdf/2611.41067#page=65). Their proof already supports binary multiplicities in the fixed-class case. A reduction below also covers one-dimensional exponential coefficients of fixed support. Claims of priority for that special case would be risky. The distinctive issue is a uniform relative bound for arbitrary simultaneous linear cuts, including rare equalities, with variable binary coefficients and multinomial row totals. This search cannot establish priority.

## What the sources give

| Source | Scope and consequence |
|---|---|
| [Chen et al., Thm. A.1, proof of A.2 Steps 1 and 6](https://arxiv.org/pdf/2611.41067#page=65) | Fixed number \(m\) of distinct positive integer item costs \(a_i\). Grouping \(n_i\) identical items gives exactly \(\sum_{a\cdot k\le T}\prod_i\binom{n_i}{k_i}\). Deterministic relative error \(\varepsilon\) costs \(O_m(n+\log^{O_m(1)}(n+1/\varepsilon+2))\) word operations. The first scan builds the histogram. With \(A=0\) in their notation all later operations use it. Supplying the histogram directly gives polynomial bit cost in \(\log n,\log T,b\) and cost bit lengths at \(\varepsilon=2^{-b}\) by simulating polynomial-bit words. This last observation is an inference from their proof. Item costs are constraint coefficients, distinct from arbitrary rational multiplicative weights. |
| [Chen et al., Thm. A.2 and Cor. A.3](https://arxiv.org/pdf/2611.41067#page=65) | More item types from several progressions are permitted with dependence linear in the largest progression index \(A\). The slice-probability application gives additive accuracy. The method uses a tilted product distribution, joint Fourier inversion, and exact lattice sums. Its relative guarantee for a single threshold uses control of the tilted normalizer relative to the target. |
| [De Loera, Hemmecke, Köppe and Weismantel, Lemmas 3.1 and 3.3(i)](https://arxiv.org/pdf/math/0410111#page=3), [Chen et al., §2.3.2](https://arxiv.org/pdf/2611.41067#page=9) | Exact rational polynomial weights on bounded rational polytopes in fixed dimension, polynomial in degree and encoding length. This is precisely the final polynomial summation step. Factorial weights on intervals of exponential length need an additional approximation with uniform error relative to the mass. |
| [Sontag and Zeilberger, Thms. 1–2](https://sontaglab.org/FTPDIR/sontag_zeilberger_aam2010.pdf#page=4), [Takayama, Kuriki and Takemura, Prop. 2 and Thms. 4–6](https://arxiv.org/pdf/1510.02269#page=3) | The Poisson fiber normalizer, factorial moments, tilting invariance and interior-ray asymptotics are established. Fixed parameters and interior rays do not provide a uniform relative approximation theorem for every binary matrix and target. See [the earlier comparison](FiberPrior.md). |
| [Barvinok, Computing the Theta Series (2026)](https://www.theoryofcomputing.org/articles/v022a009/v022a009.pdf#page=1) | Randomized approximation of Gaussian sums on the full lattice under spectral hypotheses, in variable dimension. It addresses a different regime from deterministic high precision on arbitrary polyhedral intersections. |
| [Leake and Mohammadi Yekta, v2](https://arxiv.org/abs/2609.39917) | Deterministic bounds for totally unimodular polytopes within an explicit exponential factor. This form of log-concavity gives a different approximation guarantee. |

An explicit failure of threshold subtraction uses \(N\) unit items and one item of cost \(N+1\). The cumulative counts at \(N,N+1\) are \(2^N,2^N+1\). The difference is 1. Complementation gives the same conditioning problem from the other side. Relative error on the two cumulative counts alone requires \(\Omega(N)\) bits to control this difference to constant relative accuracy in the worst case. This example concerns one reduction, not a lower bound for other methods.

## An indirect overlap for fixed positive costs

Here is a consequence of the histogram algorithm. Let \(m\) be fixed, \(1\le a_i\le A\), \(c_i>0\) rational with \(2^{-L}\le c_i\le 2^L\), and \(T\ge1\). The desired fiber mass is
\[
 Z_T=[u^T]\exp\left(\sum_i c_i u^{a_i}\right)
   =\sum_{a\cdot k=T}W(k),\qquad W(k)=\prod_i c_i^{k_i}/k_i!.
\]
First check feasibility by [Lenstra](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf), returning zero if empty. We show that a single histogram call suffices in polynomial bit time when \(A\) is fixed or polynomially bounded numerically.

For \(a\cdot k=T-\delta\), \(\delta\ge1\), start with any target solution \(y\). In \(d=y-k\), while \(d_i\ge a_j,\ -d_j\ge a_i\) replace \(d\) by \(d-a_j e_i+a_i e_j\). This decreases the one-norm and keeps \(k+d\) feasible for the target. At termination either all positive coordinates are less than \(A\) or all negative magnitudes are less than \(A\). Since \(a\cdot d=\delta\), we obtain \(\|d\|_1\le\delta+2mA^2\). This argument proves existence and need not be implemented. One coordinate increment or decrement between feasible box counts changes its weight by a factor at most \(2^L(T+1)\) in either direction. Consequently, for \(C=(2^L(T+1))^{1+2mA^2}\),
\[
                  W(k)\le C^\delta Z_T.
\]

Set \(M\) to a power of two at least \(2^{b+8}\max((T+1)^m C,(T+1)^2 2^L)\) and supply multiplicities \(n_i=\lfloor c_i M^{a_i}\rfloor\). Merge equal costs by Vandermonde convolution. For \(a\cdot k\le T\),
\[
  \prod_i\binom{n_i}{k_i}=M^{a\cdot k}W(k)(1-\theta_k),
  \qquad 0\le\theta_k\le (T+1)^2 2^L/M .
\]
This follows from the falling factorial product, since the total of the discarded fractions is bounded by \(\sum_i k_i(k_i+1)/(2c_i M^{a_i})\). Dividing the threshold result by \(M^T\) scales the target correctly. The total lower-layer contribution is at most \((T+1)^m C Z_T/M\). Calling A.1 with relative error \(2^{-b-5}\) therefore suffices, with room for rounding. The scale division is a signed exponent shift.

For arbitrary binary \(a_i\), the explicit histogram parameters can need exponentially many bits. Similarly, combining several constraints into one mixed-radix equality may create exponential costs. Thus this reduction does not imply the simultaneous-cut theorem. The overlap is nevertheless larger than the literal threshold statement.

## Scope and boundaries

* Fixed term count and binary powers of positive sparse polynomials correspond to fixed row totals plus affine equalities encoding exponents. For exponential-polynomial coefficients use unassigned reciprocal factorials. The number of exponent coordinates can enter through the constraint list. For exponentials a zero exponent column should be factored out as an explicit scalar exponential before imposing a finite box.
* With input-length lists of affine forms, a fixed underlying dimension still permits a polynomial-size hyperplane arrangement. [A separate internal proof](WeightConvex.md) handles any polynomial weight exponent close on the real polytope to an unknown convex function within a polynomial additive budget.
* [An explicit counterexample to a stronger theorem](WeightHardness.md) allows reciprocal binomial factors. That enlargement admits an NP-hard two-variable gap problem even with all terms positive. Ordinary products retain the convex entropy estimate. No hardness obstruction to their proposed bit bound emerged.
* The algorithms address relative error with scaled output. They imply neither exact values nor reliable evaluation in fixed machine precision. If the number of independent count variables grows, detecting a positive coefficient in \(\prod_i(1+x^{a_i})\) already gives subset sum.

[Arithmetic checks](weight_sanity.py) cover three small instances of the histogram reduction at exact rational precision, and five instances of the reciprocal-binomial obstruction using high-precision logarithms. The [output](weight_sanity.log) is a sanity check only. The fixed-nullity extension in [the accompanying proof](WeightConvex.md#arbitrary-support-with-bounded-nullity) allows the support size to grow if the equality system leaves boundedly many independent counts.
