# Mixed derivatives of exponentials of fixed-support polynomials

Private proposed theorem. This is a transfer of the [count method](../Method.md) to general monomials. The probability estimate has an [independent internal review with details](FiberReview.md). No external review or priority claim.

## Claim

Fix a nonnegative integer matrix \(A=[a_1,\ldots,a_m]\) of rank \(r\) with nonzero columns in \(\mathbb N^d\). Let
\[
    f(x)=\exp\left(\sum_{j=1}^m c_j x^{a_j}\right),\qquad c_j>0.
\]
For arbitrary multi-index \(\alpha\) and positive rational \(c_j\) given in binary, the following tasks have a deterministic algorithm of bit cost polynomial in the input length and the requested precision \(b\ge1\), for this fixed \(A\).

* Compute \(D^\alpha f(0)\) and all its ordinary first derivatives with respect to \(c_j\).
* Return exact zeros and give positive results to relative error at most \(2^{-b}\), as mantissas with binary integer exponents.

A single set of at most \(O_A((1+b)^{m-r})\) candidate count vectors suffices. The constant can be large even at small rank. This bound counts candidate vectors after preparing the tilt. It does not count individual bit operations. In particular this is not a polynomial bound uniform in matrix size. The method does not treat arbitrary signs, where cancellation may be severe.

## 1. A single positive sum

Put \(\mathcal F_\beta=\{y\in\mathbb N^m:Ay=\beta\}\) and \(w(y)=\prod c_j^{y_j}/y_j!\). Direct expansion gives
\[
 D^\alpha f(0)=\alpha!\sum_{\mathcal F_\alpha}w(y),\qquad
 \partial_{c_j}D^\alpha f(0)=\frac{\alpha!}{c_j}\sum_{\mathcal F_\alpha}y_j w(y).
\]
For any \(t>0\) take independent Poisson variables \(Y_j\) with means \(\lambda_j=c_j t^{a_j}\). On the fiber their joint mass equals \(e^{-\sum\lambda_j}t^\alpha w(y)\). We will sum the *original* weights on selected points. The Poisson formula only guides selection and analysis. The elementary shift \(y\mapsto y-e_j\) on terms with \(y_j>0\) turns the inserted sum into an ordinary sum for \(\beta=\alpha-a_j\).

## 2. Finding a tilt in polynomial bit cost

Take \(B=2+\sum_j\|a_j\|_1\). Seek a positive rational \(t\) satisfying the strict inequalities
\[
                         \|A\lambda-\alpha\|_1<B .                 \tag{1}
\]
If none exists the desired answers are all zero. Indeed if \(Ay=\alpha\) is feasible, minimize on the real span of the columns
\[
       \sum_j \left[c_j e^{a_j^T z}-(y_j+1)a_j^T z\right].
\]
Each scalar summand is bounded below and tends to infinity at either end. On this span some \(|a_j^T z|\) tends uniformly beyond any bound as \(\|z\|\to\infty\), since the maximum of these moduli is a norm. A minimizer exists, and the gradient lies in the span, hence vanishes there. The vector \(t=\exp z\) then has \(A\lambda=\alpha+A\mathbf1\), strictly satisfying (1). An open neighborhood does too. This handles targets on proper faces of the cone.

Here is one theoretical algorithm. Regard the coefficients and targets as real parameters, write (1) by all signed sums and include \(t_i>0\). By [Tarski–Seidenberg projection](https://msl.cs.illinois.edu/planning/node293.html), precompute for each prefix of \(t\) a fixed Boolean combination of polynomial tests expressing existence of the remaining coordinates. All degrees and numbers of tests depend only on \(A\). At each stage substitute the binary rational inputs and the chosen rational prefix. The permissible next coordinates form a nonempty open set, since they project a nonempty open section. Test one rational point from each interval cut out by the real roots of the nonzero univariate test polynomials. Ignore identically zero polynomials after evaluating their tests. This suffices even if a chosen root itself would pass.

For clarity, forming the squarefree part of the product of these polynomials takes polynomial bit cost by fixed degree. Its cleared coefficients have bit length \(O_A(L)\) if current data have \(L\) bits, and all roots have modulus at most \(2^{O_A(L)}\) by the leading-coefficient bound. The nonzero integer discriminant and the product formula for root differences separate distinct roots by \(2^{-O_A(L)}\). Bisect only intervals containing roots using Sturm counts, treating rational roots at split points separately. This uses polynomial work and produces rational test points of \(O_A(L)\) bits, including on the two unbounded intervals. There are only \(d\) stages. Thus (1) has a polynomial-bit rational solution whenever needed. Quantifier elimination is an existence and bit-cost argument. A numerical saddle solver with a verified residual is far preferable for practical instances.

## 3. Which counts to inspect

Call a count large if \(\lambda_i\ge1\), rare otherwise. Sort by decreasing mean and greedily keep independent columns as pivots. Call the large pivots \(U\), free large columns \(F\), and free rare columns \(G\). Let \(\Delta\) be a common positive multiple of the nonzero absolute minors of \(A\). Each \(j\in F\) satisfies
\[
           \Delta a_j=\sum_{i\in U}q_{ij}a_i,\qquad
           q_{ij}\in\mathbb Z,\quad q_{ij}\ne0\Rightarrow\lambda_i\ge\lambda_j.
\]
This follows by solving in the pivots available when \(j\) was skipped. The integers are bounded in terms of \(A\).

Take an integer \(H=C_A(1+b)\) for a sufficiently large effective constant. Use all integers from 0 through \(H+1\) for each \(j\in G\). For each \(j\in F\) put
\[
 r_j=1+\Delta\left\lfloor\sqrt{\lambda_j/H}/\Delta\right\rfloor,\quad
 W_j=\lceil\sqrt{H\lambda_j}\rceil+H+1 .
\]
Keep the nonnegative counts congruent to \(\lfloor\lambda_j\rfloor\bmod r_j\) within \(W_j\) of \(\lambda_j\). Complete pivot counts uniquely by solving \(Ay=\alpha\), rejecting inconsistent, nonintegral or negative vectors. Every operation in this selection uses rational comparisons or integer square root. For each accepted vector add its original weight and the \(m\) count insertions, multiplying all sums by \(\prod_{j\in F} r_j\). Finish with the scalar factors of Section 1. There are \(m-r\) free coordinates and \(O_A(H)\) choices per coordinate.

## 4. Why the estimates are relative

Use [the detailed probability lemma](FiberReview.md) with residual bound \(B+\max_j\|a_j\|_1\) to allow all shifts. Its three key estimates are recalled here. Write \(P=\Pr(AY=\beta)\), \(W=\prod_{i\in U}\lambda_i^{-1/2}\), and, on a nonempty fiber, let \(M\) be the maximum of \(\prod_{\lambda_j<1}\lambda_j^{y_j}\) over that fiber.

1. \(P\ge c_A M W\). A maximizer can be moved toward \(\lfloor\lambda\rfloor\) while preserving feasibility and never increasing a rare coordinate. The resulting displacement can be bounded by a constant using minimal integer solutions in each orthant. Moving independently along the large free column relations supplies \(\gtrsim_A\prod_{j\in F}\sqrt{\lambda_j}\) feasible points within fixed multiples of a standard deviation. These points compensate for the small individual masses of free large counts.
2. Keeping the residue classes, with the multiplier, changes \(P\) by at most \(C_A M W e^{-c_A H}\). Condition on *feasible* rare counts first. The sum of their masses is at most \(e^m M\). In the Fourier integral for the remaining counts, reserve half the damping of the independent pivot phases to obtain \(O_A(W)\). The integer relations force the remaining damping to dominate a constant times \(\sum_{j\in F}\lambda_j(1-\cos(\Delta\theta_j))\) for residue characters \(\theta_j\). Coprimality permutes those characters. Summing all nontrivial terms gives exponential decay in \(H\).
3. Discarded tails cost at most another \(C_A M W e^{-c_A H}\). Rare coordinates retain a factorial denominator even after factoring out \(M\). Large free coordinates have uniformly bounded stride-weighted Gaussian and exponential sums, with exponentially small tails beyond the windows. Pivot masses cost at most \(O_A(W)\).

Constants in different displays can differ. The estimates use elementary bounds with computable constants, including the displacement bound in the linked lemma. They do not require computing \(M\). They hold for any residues. Shifting an inserted count by one shifts the corresponding residue by one, and the extra window padding includes the translated required interval. The slightly wider windows only decrease the omitted positive mass. Choosing \(C_A\) large enough gives relative error at most \(2^{-b-3}\) simultaneously in all positive sums. Infeasible fibers contribute exactly zero. Conversely a feasible fiber cannot give an empty sum by the relative bound. The same reasoning applies separately to the zero pattern of the insertions.

## 5. Numerical output and bit count

Nonnegative nonzero columns give \(\sum y_j\le\|\alpha\|_1\) on every accepted point. Use ordinary integer arithmetic for the counts. For positive terms evaluate the logarithms
\[
 \sum_i\log(\alpha_i!)+\log\prod_{j\in F}r_j+
             \sum_j\big(y_j\log c_j-\log(y_j!)\big)
\]
and add \(\log y_j-\log c_j\) for a nonzero insertion. These logarithms have polynomial bit length to absolute precision \(2^{-b-O_A(1)}\). A factor \(y_j\) only needs \(O(\log(2+\|\alpha\|_1))\) extra fractional bits.

For example, use the [positive-real Stirling remainder bound](https://dlmf.nist.gov/5.11#ii) and the [Bernoulli number formula](https://dlmf.nist.gov/24.8#i). For \(n\ge2k\) the log-factorial series through index \(k-1\) has error at most \(4(2k-2)!/((2\pi)^{2k}n^{2k-1})\). Thus \(k=O_A(b+1)\) with suitable guard bits suffices. Smaller factorials can be formed exactly. Bernoulli numbers at these indices can be obtained from the triangular recurrence with polynomially many bits, for example by expanding the reciprocal of \((e^x-1)/x\) after clearing coefficients through degree \(2k\) with one common factorial. Evaluate elementary logarithms by rescaling to \([1,2]\) and using the series for twice the inverse hyperbolic tangent at \((x-1)/(x+1)\). The constant \(\pi\) can be obtained by a fixed rapidly convergent arctangent identity.

Convert each approximate log to a mantissa and binary exponent by subtracting an integer multiple of \(\log 2\) leaving a bounded argument. Either neighboring exponent is valid near a rounding boundary. Exponent bit lengths are polynomial. The exponential on a bounded interval uses a polynomial number of Taylor terms. Retain \(b+O_A(1+\log(b+2))\) significant bits in positive additions and log computations with additional guard bits for cancellation and integer multipliers as above. In a sum one can discard terms more than \(b+\lceil\log_2(\#\mathrm{terms})\rceil+O(1)\) binary places below the largest, and align the rest exactly at that precision. This avoids shifting a mantissa by the size of a huge exponent. Choosing guard constants to keep numerical error below \(2^{-b-2}\) leaves the final error below \(2^{-b}\). All work is polynomial in input length and \(b\) for fixed \(A\).

The [bit-complexity review](BitReview.md) gives an independent elementary implementation of the last step by dyadic blocks and power sums. It also checks the feasibility test and the role of fixed support.

[Complex phases on a single lattice](PhaseCrit.md) gives an absolute error bound measured against the sum of absolute summands, and an example where using the original stride loses all cancellation.
