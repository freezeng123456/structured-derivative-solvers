# Prior art for positive exponential coefficients

Internal search, 13 December 2026. Fix nonnegative integral \(A\) with nonzero columns \(a_j\). For binary \(\alpha\) and positive rational \(c\), consider
\[
 Z(\alpha;c)=[x^\alpha]\exp\sum_j c_j x^{a_j}=\sum_{Ay=\alpha,\ y\ge0} c^y/y!,
 \qquad \partial_{c_j}Z=Z(\alpha-a_j;c).
\]
The sought bound is deterministic time polynomial in input bit length and \(b\) for relative error \(2^{-b}\), exact zeros and binary-scaled output. The inputs include the explicit monomials. This is stronger access than black-box evaluations of an analytic function.

**Assessment.** I found exact precedents for the problem, shifts and tilt, plus closely related sparse Fourier methods. I found no theorem giving the stated uniform bit guarantee on these fibers. This search does not establish priority. Since \(A\) is fixed, the shifts cost a constant number of value problems and zero testing already follows from [Lenstra (1983)](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf). The main issue is relative accuracy at positive, possibly tiny coefficients.

| Source | Scope and distinction |
|---|---|
| [Sontag and Zeilberger (2010), Thms. 1–2, §3](https://sontaglab.org/FTPDIR/sontag_zeilberger_aam2010.pdf#page=4) | The identical generating function and factorial-moment shifts for independent Poisson counts conditioned on linear observations. They report linear work in \(\|\alpha\|_1\) after recurrence construction, subject to avoiding singular steps. |
| [Takayama, Kuriki and Takemura, Eq. 1, Prop. 2, §6](https://arxiv.org/pdf/1510.02269) | Same normalizer and invariance of conditional probabilities under \(c_j\mapsto c_j t^{a_j}\). In the linked version Thms. 4–6 give interior-ray asymptotics for \(k\beta\) with fixed parameters. They give no uniform finite-precision bound over varying directions and weights. |
| [Mano and Takayama, Alg. 2.8, Prop. 2.9](https://arxiv.org/pdf/2110.14992#page=12) and [Tachibana et al. (2020), Thm. 2](https://msp.org/astat/2020/11-2/astat-v11-n2-p02-s.pdf) | Contiguity methods. The sampler cost grows linearly in total count under unit-cost rational arithmetic and excludes initialization. The two-way table paper analyzes modular evaluation of a chain of transformations. |
| [Bostan, Gaudry and Schost (2007), §1](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf) and [Bornemann (2011)](https://arxiv.org/abs/0910.1841) | Fast selected terms for fixed polynomial-coefficient recurrences use roughly square-root-many ring operations in the index under suitable hypotheses. Cauchy saddle radii address numerical conditioning for univariate analytic derivatives. Neither bound supplies the desired multivariate bit complexity. |
| [De Loera et al., Lemma 3.1](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=3) | In fixed dimension polynomial lattice weights are tractable in time polynomial in degree and data size. Applying this to reciprocal factorial weights would require additional localization and approximation estimates. |
| [Diakonikolas, Kane and Stewart, §§1–3](https://arxiv.org/abs/1511.03592) | Sparse Fourier representation and evaluation for sums of categorical variables under total variation error. Tiny individual probabilities require a separate relative analysis. |
| [Chen, Ma, Mao and Zhang, December 2026 preprint, Appendix A](https://arxiv.org/pdf/2611.41067#page=65) | Close methodological precedent. Thm. A.1 gives a deterministic relative count for subsets below a threshold with fixed distinct weight count, in linear word count plus polylogarithmic work in \(n+1/\varepsilon\) on a word RAM. Their proof combines tilting, sparse joint Fourier inversion and fixed-dimensional lattice sums. Relative errors on two cumulative counts need not survive subtraction to a point probability. The weights here are reciprocal factorials and the constraints are simultaneous equalities. |

The narrower potential contribution is the uniform rare-count relative estimate and the alternative exponents in the number of inspected points, [nullity](FiberReview.md) or [rank](Dual.md). These estimates alone imply neither a practical cutoff nor fixed-precision stability. See [BitReview.md](BitReview.md) for the separate tilt and bit accounting.
