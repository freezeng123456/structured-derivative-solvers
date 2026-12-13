# Complex coefficients on one count lattice

Private independent internal review of [Theorem](Theorem.md) and [FiberReview](FiberReview.md). No external review.

**Verdict.** For nonzero Gaussian rational coefficients the fixed-support bound survives. One lattice of \(O_A((1+b)^{m-r})\) candidates gives error \(\le 2^{-b}S\) separately for the value and each coefficient derivative, where \(S\) is that output's sum of absolute summands. This includes structural zeros. It gives no relative guarantee under cancellation. Only the choice of strides needs a substantive change.

**Exact failure of unmodified thinning.** Take rows \((1100),(0011),(1010)\) of \(A\), coefficients \((1,1,1,-1)\), target \((n,n,n)\), and tilt \((n/2,n/2,1)\). Then \(\Delta=1\), all means are \(n/2\), and the fiber is \((s,n-s,n-s,s)\). Up to a common factor the terms are \((-1)^s\binom ns^2\). For \(n=2h(2K-1)^2+1\), \(h,K\ge1\) integers, the sum vanishes by pairing. Whichever column is free, the proposed stride \(2K\) fixes parity. The sampled magnitude is \((1+O_A(e^{-c_Ah}))S\) by the positive result, even after truncation.

## Damping with phases

Use the positive tilt for \(|c_j|\). Write \(c_j/|c_j|=e^{i\phi_j}\), and for each free high column set
\[
 x_j=(\Delta\phi_j-\textstyle\sum_{i\in U}q_{ij}\phi_i)/(2\pi)\pmod1,
 \qquad \|x\|=\operatorname{dist}(x,\mathbb Z).
\]
For each feasible rare vector its phase has modulus one. In the Fourier integral in FiberReview replace pivot phases by \(a_i\cdot\theta+\phi_i\), and free phases by \(a_j\cdot\theta+\phi_j+2\pi k_j/s_j\) for stride \(s_j\). The integer relation cancels \(\theta\) in the chord estimate. Translating the pivot torus preserves Haar measure. Thus the absolute contribution of each character, summed over feasible rare vectors, is bounded by
\[
 C_A M W\prod_{j\in F}\exp[-c_A\lambda_j\|x_j+\Delta k_j/s_j\|^2].
\]
Here \(1-\cos(2\pi x)\ge8\|x\|^2\). The all-zero character is the desired twisted probability. It remains to control all other characters.

## A stride avoiding every nonzero alias

Suppress \(j\). Start with \(r=1+\Delta\lfloor\sqrt{\lambda/h}/\Delta\rfloor\). If \(r=1\), set \(s=1\). Otherwise put \(\eta=1/(16\Delta)\) and choose rational \(u\in[-1/2,1/2]\) with \(\|x-u\|\le\eta/(8r)\). Use the first applicable rule.

1. If \(r|u|\le1/4\), keep \(s=r\). Every nonzero residue \(q\) has \(\|x+q/s\|\ge (3/4-\eta/8)/s\).
2. If \(\|ru\|\ge\eta\), keep \(s=r\).
3. If \(|u|\ge4\eta\), take \(s=2r-1\). Then \(\|su\|\ge |u|-2\|ru\|\ge2\eta\).
4. Otherwise take \(s=r+\Delta\lceil1/(4\Delta|u|)\rceil\). Then \((s-r)|u|\in[1/4,1/2)\), so \(\|su\|\ge1/4-\eta\). Also \(s-r<r+\Delta\) since \(r|u|>1/4\).

Always \(s\equiv1\pmod\Delta\), \(r\le s\le3r\). In rules 2–4, \(\|sx\|\ge\eta-3\eta/8\ge\eta/2\). Thus every nonzero \(k\bmod s\) satisfies \(\|x+\Delta k/s\|\ge\eta/(2s)\), including rule 1 by coprimality.

At most two translated residues have distances in each interval \([p/s,(p+1)/s)\), \(p\ge0\). Since \(s\le6\sqrt{\lambda/h}\) for \(r>1\), the nonzero-character sum in this coordinate is at most
\[
 2\sum_{p\ge0}\exp[-c_A h\max(p,\eta/2)^2/36]\le C'_A e^{-c'_A h}.
\]
The zero-character factor is at most one. Expand the product by nonempty supports. This gives a total alias error \(O_A(MW e^{-c_A h})\). In the positive tail proof the bound \(s\le6\sqrt\lambda\) suffices, changing only the envelope constant. Also \(s\ge r\) preserves the candidate bound. Apply the positive lower bound for each separate target, choosing \(h=C_A(1+b)\). Shifting \(y\mapsto y-e_j\) changes only the residue and window as in Theorem, with the same phases, tilt and strides. The original padded grid therefore handles every gradient. The positive sampled sums are each \(\le2S\) since the same strides also separate nonzero residues by at least \(1/s\) when the phases are set to zero.

The constants matter in practice. For the example above at \(h=20,\ K=2,\ n=361\), exact integer summation on the padded grid gives errors about \(1.0000S\) and \(0.02039S\) at strides 4 and 7 respectively. The theorem does not equate \(h\) with the number of accurate bits.

## Bit implementation

Let \(N=\|\alpha\|_1\). For the tilt only, use rational lower approximations \(v_j\le |c_j|\le v_j(1+1/(N+B))\), obtained by scaled integer square roots. Apply Theorem §2 to \(v\). With the returned rational tilt the true means have residual \(<B+1\), since \(\|A(v_j t^{a_j})_j\|_1<N+B\). Enlarge the residual constant accordingly. True \(\lambda_j^2\) are rational, so ordering, floors and window endpoints use exact comparisons by squaring or fourth powers. Compute \(u\) from the argument of the nonzero Gaussian rational \(c_j^\Delta\prod_i c_i^{-q_{ij}}\) to \(O_A(1+\log r)\) fractional bits. Reduce by quadrant and reciprocal to slopes in \([0,1]\), then subtract \(\pi/4\) for slopes above \(1/2\). The arctangent series now has argument of modulus at most \(1/2\), and \(\pi/4=\arctan(1/2)+\arctan(1/3)\). Only comparisons on the rational approximation are needed.

Evaluate positive magnitudes as in Theorem §5 with \(\log|c|=\frac12\log|c|^2\). For phases use repeated squaring of normalized coefficients, reducing the exponent by one for an insertion. With \(\delta\) absolute error per normalization or complex multiplication, the error in a product of \(n\ge1\) unit factors is at most \((1+\delta)^{2n-1}-1\) by induction on the multiplication tree, including reused squares. Thus \(b+\lceil\log_2(N+1)\rceil+O_A(1)\) fractional bits suffice for this part with guard constants. For each output align terms to its largest magnitude exponent and round real and imaginary parts to \(b+\lceil\log_2(1+\#\text{candidates})\rceil+O_A(1)\) fractional places on that scale, dropping smaller terms and adding the retained integers exactly. The bound \(2S\) controls accumulated error with no dependence on the size of the cancelled answer. All bit costs are polynomial for fixed \(A\).

**Shorter option.** If an early zero answer is acceptable, keep the original strides. When some \(\lambda_j\|x_j\|^2\ge h/16\), the all-zero character bound justifies zero for all targets. Otherwise every nonzero residue with distance \(p/r\) from zero satisfies \(\sqrt\lambda\|x+\Delta k/r\|\ge p\sqrt h/2-\sqrt h/4\ge p\sqrt h/4\). Use overlapping thresholds (e.g. \(h/64\) for the zero decision and \(h/16\) for keeping the grid) for approximate comparisons. The adaptive construction above needs no early zero branch.

[Two exact checks](phase/README.md) quantify the alias error. For a relative guarantee under a separate weak-interaction assumption see the [logarithmic method](../Saddle/README.md).
