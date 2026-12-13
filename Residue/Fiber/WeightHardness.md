# Reciprocal binomial coefficients give a hardness boundary

Private argument, 13 December 2026. No outside review. The target on the tractable side is a product of ordinary multinomial coefficients with positive rational exponential weights. This argument concerns a larger class in which individual binomial factors may also occur in the denominator. Every summand is positive.

**Claim.** Unless P = NP, there is no deterministic polynomial bit algorithm for relative error \(1/2\) on all sums over a two-dimensional integer rectangle of a product of a fixed number of binomial coefficients and their reciprocals, with binary affine integer arguments. All factors are defined throughout the rectangle. No signed summation, external weights, or variable number of factors is required.

**Source problem.** By [Manders and Adleman (1978)](https://www.sciencedirect.com/science/article/pii/0022000078900442), feasibility of \(ax^2+by=c\) in nonnegative integers is NP-complete for binary natural data. Zero parameters are trivial and can be handled first. Assume \(a,b,c\ge1\). Work on
\[
 0\le x\le c,\qquad 0\le y\le\lfloor c/b\rfloor,\qquad z=c-by .
\]
This contains every solution. Write \(B=\lceil\log_2((c+1)^2+1)\rceil\). We construct a positive weight \(W\) with
\[
 |\log W(x,y)+48B(ax^2-z)^2|<1
\]
uniformly on the lattice rectangle.

**Finite differences.** For an integer \(s\ge0\) and \(k=2,3,4\), set \(N=M^k,\ t=M^{k-1}s\), using a common large integer \(M\). With forward differences in \(r\), put
\[
 D_k(s)=\left.\Delta_r^{k-1}\log\binom{N+(r+1)t}{t}\right|_{r=0}.
\]
The binomial logarithm equals \(\sum_{j=1}^t\log(N+rt+j)-\log(t!)\). Thus
\[
 D_k(s)=(-1)^k(k-2)!\sum_{j=1}^t
   \int_{[0,t]^{k-1}}
   \frac{du}{(N+j+\sum u_i)^{k-1}} .
\]
At \(t=0\) both sides vanish. The identity follows by iterating the fundamental theorem of calculus. Replacing the denominator by \(N^{k-1}\) gives the leading term because \(t^k/N^{k-1}=s^k\). Since \(1-(1+v)^{-(k-1)}\le(k-1)v\) for \(v\ge0\) and \(j+\sum u_i\le kt\),
\[
 |D_k(s)-(-1)^k(k-2)!s^k|\le k!\,s^{k+1}/M.
\]

For \(k\) nonnegative affine integer forms \(u_i\), write
\[
 P_k(u_1,\ldots,u_k)=
   \sum_{S\subseteq[k]}(-1)^{k-|S|}D_k\left(\sum_{i\in S}u_i\right).
\]
By polarization its leading term is \((-1)^k(k-2)!k!\prod_i u_i\). Define
\[
 \log W=-P_4(Bax,x,ax,x)-16P_3(Bax,x,z)-24P_2(Bz,z).
\]
The three leading terms add to \(-48B(ax^2-z)^2\). All subset sums above are bounded by \(U=4(B+1)(a+1)(c+1)\). Take \(M=4096U^5\). Total log error is bounded by
\[
 (16\cdot24+16\cdot8\cdot6+24\cdot4\cdot2)U^5/M<1.
\]
Expanding the finite differences uses at most \(16\cdot8+16\cdot8\cdot4+24\cdot4\cdot2=832\) factors with exponent \(+1\) or \(-1\). The construction outputs binomial factors directly. All arguments have polynomial bit size. They satisfy \(0\le t\le N+(r+1)t\) on the entire rectangle.

**Gap.** A yes instance gives a sum at least \(e^{-1}\). A no instance gives a sum at most \(2^B e^{1-48B}\). A relative \(1/2\) answer distinguishes the two at threshold \(1/8\), also in mantissa and signed binary exponent format. This proves the claim.

One may replace \(y\) by \(\lfloor c/b\rfloor-y\) to make the affine argument coefficients nonnegative. Equivalently, the hard weights are balanced factorial ratios since each binomial coefficient and its reciprocal are balanced separately. The ordinary multinomial product theorem is unaffected. The construction explains why arbitrary cancellation of curvatures in factorial ratios requires a separate hypothesis.
