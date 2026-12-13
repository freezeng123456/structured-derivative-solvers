# How the residue solver works

Fix positive parameters as in the [overview](README.md). Put \(a_i=u_i t_i,\ c_i=v_i t_i\), where \(t>0\) is a numerical tilt. Use independent Poisson variables
\[
 S_i\sim{\rm Pois}(b_i t_i),\quad J_i\sim{\rm Pois}(d_i t_i^2/2),\quad
 E_{ij}\sim{\rm Pois}(a_i c_j)\quad(i<j).
\]
Write \(D_i=S_i+2J_i+\sum_{j<i}E_{ji}+\sum_{j>i}E_{ij}\). If \(\Lambda\) is the sum of all Poisson means, the probability generating function gives
\[
 D^\alpha f(0) = \alpha!\, e^\Lambda t^{-\alpha}\Pr(D=\alpha).
\]
This identity holds for every positive tilt. The implementation approximates \(t_i(b_i+(Kt)_i)=\alpha_i\) by simultaneous multiplicative updates. The log-space objective \(\Lambda-\alpha\cdot\log t\) is strictly convex and coercive by the positive singleton terms and targets. The derivative with respect to a log parameter, divided by the derivative value, equals the corresponding expected count given \(D=\alpha\). The counts are \(S_i,J_i,\sum_{j>i}E_{ij},\sum_{j<i}E_{ji}\) respectively. This follows by differentiating the unnormalized series, so no derivative of the numerical tilt or rounding operation is needed.

## One crossing count

At site \(i\), let \(A,B,C\) count edges ending here, bypassing this site and starting here. They are independent Poissons of respective means
\[
 (\sum_{j<i}a_j)c_i,\quad(\sum_{j<i}a_j)(\sum_{j>i}c_j),\quad a_i(\sum_{j>i}c_j).
\]
The two cut counts are \(h=A+B,\ k=B+C\). Conditioned on either total, the two sides of that cut are independent. Indeed conditioned on a crossing count, its pairs of endpoints are independent draws from probabilities proportional to \(a_j\) on the left and \(c_j\) on the right, by Poisson splitting and the rank-one assumption. The remaining edges and local counts do not cross the cut.

For local masses \(q_i(l)=\Pr(S_i+2J_i=l)\), form
\[
 T_i(h,k)=\sum_z p_A(h-z)p_B(z)p_C(k-z)q_i(\alpha_i-h-k+2z).
\]
Here \(p\) denotes the indicated Poisson mass. This is the joint probability of the two labels and the prescribed local degree. Given a prefix message conditional on \(h\), sum its product with \(T_i\) over \(h\) and divide by the unconditional mass of \(k\). Start and end at zero. Reverse the construction for suffixes. Contract both messages with the joint table weighted by a count, dividing just by the final probability to get a conditional expectation. All sums use nonnegative terms.

## Restricting to a sublattice

At each of the \(n-1\) internal cuts keep the residue of the nearest integer to its mean modulo \(r\). At each of the \(n-2\) internal sites separately impose the analogous restriction on \(B\). For \(n\ge2\) this is an invertible integer change of the \(2n-3\) independent row and column labels of the upper triangle. Multiply the result by \(r^{2n-3}\), split between transitions. Each local singleton count may use another odd modulus, rescaled similarly. Only exact integer solutions of the original degree equations contribute. The approximation is to the sum over these solutions.

The [character estimates](Alias.md) bound the effect of keeping one residue instead of all labels. Use a spanning path on the bipartite graph of row and column labels. Nonzero characters force phase loss on that path or in a loop variable. Doubling is invertible for odd modulus. An additional estimate using the singleton means permits an even modulus when those means sufficiently suppress the other parity peak. With weak singletons a two-variable test showed nearly unit relative bias from an unguarded even modulus. The [review](ResidueReview.md) treats the additional singleton stride, tail truncations and gradients via one-count shifts.

**Arithmetic scaling.** Fix \(n\), strictly positive fixed parameters and comparable \(\alpha_i=\Theta(N)\). Suppose the tilt has \(\mathbb E D_i-\alpha_i=O(\sqrt N)\) and \(t_i=\Theta(\sqrt N)\). Retaining a Poisson window of radius \(O(\sqrt{H\lambda}+H)\) at mean \(\lambda\), one can take cut strides of order \(\sqrt{N/H}\) and singleton strides of order \(N^{1/4}/\sqrt H\). The number of retained positions per axis is \(O(H)\) as \(N\to\infty\) at fixed \(H\). For fixed relative tolerance, \(H\) can be chosen independently of \(N\) by the conditional probability lower bound in the review. The direct tables take \(O(nH^3)\) work and \(O(nH^2)\) storage with parameter-dependent constants, in addition to tilt, mean setup and scalar reconstruction. The executable computes bypass means by a simple cubic loop in \(n\). A prefix and suffix product also suffices.

This is an asymptotic arithmetic argument. The frozen \(H=43+1.5n\) is a tested choice. There is no uniform binary64 guarantee. The code guards a total order exceeding \(2^{29}\), failed tilt iteration, invalid cut endpoints and oversized tables. A small rate or poor conditioning can still make an implementation impractical. Growing dimension, vanishing parameters, signed coefficients, oracle access to an unknown function or gradients with respect to independent off-diagonal entries require additional arguments.
