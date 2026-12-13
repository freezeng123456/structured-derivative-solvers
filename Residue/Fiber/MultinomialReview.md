# Internal skeptical review of the multinomial sum

For fixed \(m\), positive rational weights and nonnegative integer offsets, the proposed bound survives even with arbitrary binary rational constraints on a bounded polytope in the nonnegative orthant. Output needs a binary exponent and mantissa. Ordinary explicit rationals can require exponentially many bits already for one factorial. Positivity makes exact zero equivalent to lattice emptiness. No floating-point stability claim follows.

## Shared estimates

Split coordinates into zero singletons and integer intervals \([2^j,2^{j+1}-1]\). On each nonempty block \(P\), drop zero terms, write \(s_i=\beta_i+\sum_{j\in i}x_j\), \(f(t)=t\log t-t\), and set
\[
F=\sum_i f(s_i)-\sum_j f(x_j)+x\cdot\log w.
\]
Integration gives \(|\log W-F|\le E=O_m(L)\) at lattice points for input length \(L\). The Hessian in the original positive coordinates lies between \(-I\) and zero by weighted Cauchy–Schwarz.

Choose rational \(a\in P,g\) with \(g\cdot(x-a)\le1\) and \(|(g-\nabla F(a))\cdot(x-a)|\le1/4\) throughout \(P\). Approximate each log in the gradient by a rational polynomial on its factor-two interval using Taylor at the midpoint. Degree \(O_m(L+1)\) suffices for directional error \(1/8\). Impose the approximate gradient inequalities with upper bound \(1/4\) at all vertices. A true maximizer witnesses feasibility. Use [fixed-variable real feasibility, Thm. 7.8](https://www.cs.columbia.edu/~rocco/Public/dds-khintchine-journal.pdf#page=33) and coordinate bisections preserving feasibility. Pick any rational point in the final box intersected with *linear* \(P\), and evaluate the polynomial gradient there. A box diameter \(\le1/[8(1+\operatorname{diam}P+\sup\|\nabla F\|)]\) suffices by the Hessian bound. Use input bounds for these quantities. This avoids rounding off thin faces.

Within each row append its positive \(\beta_i\) as a fixed coordinate to both \(x,a\). Put \(\lambda=s_i(x)/s_i(a)\), \(r_j=x_j-\lambda a_j\). The tangent loss of \(F\) equals the sum of \(d(x_j,\lambda a_j)=x_j\log(x_j/(\lambda a_j))-r_j\) over all \(k\) augmented coordinates. Each term lies in \([r_j^2/(4a_j),r_j^2/a_j]\) by Taylor. **Dropping the offset slab fails.** For one free \(x\in[u,2u-1]\), \(u=B^2,\ \beta=B,\ w=u/(u+B)\), the tangent vanishes at \(u\). At the far endpoint \(r_x^2/u=O(1)\) while \(r_\beta^2/\beta=\Theta(B)\).

For powers of four \(t\ge1\), intersect \(P\) with \(g\cdot(a-x)\le t,\ |r_j|\le\rho_j\sqrt t\), choosing fixed dyadic \(\rho_j^2\in[a_j,4a_j]\). Call this \(P_t\). For \(M=2+4k\), \(F(a)-F(x)\le Mt\) inside, \(>t/4-5/4\) outside and \(\ge-5/4\) everywhere.

## Fixed matrix shortcut

With fixed \(A\) and just box constraints, take any lattice witness \(y\) in the block. Express \(y-a\) in nonnegative combinations of primitive integral rays of its closed orthant intersected with \(\ker A\). Subtract from \(y\) those rays with coefficients rounded down. The result stays between \(y,a\), hence feasible and within \(O_A(1)\) of \(a\). Its log loss is \(O_A(L)\). Variable matrices invalidate this uniform proximity argument.

## Arbitrary input constraints

Let \(N\) bound the lattice count from the box. Use powers of four \(C\ge4(M+1)\) and \(H\ge\log N+2E+2+(p+8)\log2+\log(m+1)\), rounding up within factor four. Find the first \(h=H,4H,\ldots\) with a lattice witness in \(P_h\) by fixed-dimensional integer feasibility, checking \(P\) first. Polynomially many steps cover \(P\) by the input bounds. The estimates above bound mass outside \(P_{Ch}\) by \(2^{-p-8}/(m+1)\) times the witness weight.

For \(h>H\), work in full-dimensional affine lattice coordinates, eliminating equations by extended gcd and unimodular changes before each width calculation. Every positive-scale slab body has the same affine hull as \(P\) by contraction toward \(a\). Let \(K=P_{h/4}\), which is lattice-free. Choose a maximum-volume vertex simplex \(v+T\Delta\) in \(K\), with \(\Delta\) the standard \(d\)-simplex. Vertex enumeration works in fixed dimension. Barycentric determinants give \(K\subset v+T[-1,1]^d\). LLL-reduce \(T^{-1}\mathbb Z^d\) with parameter \(3/4\), clearing denominators. Since \(\Delta\) contains a ball of radius \(1/(2d)\), nearest-plane rounding at its translated center forces some Gram–Schmidt length \(>1/(d\sqrt d)\). The last length is at least \(2^{-(d-1)/2}\) times this. Thus \(b_d^*/\|b_d^*\|^2=T^\top z\) for nonzero integral \(z\), giving width at most \(2\sqrt d/\|b_d^*\|\) for \(K\). Contraction about \(a\) by \(1/(4C)\) sends \(P_{Ch}\) into \(K\). Recurse on the constantly many disjoint integral \(z\)-slices of **the retained polytope**, recomputing the anchor. Depth at most \(m\) controls discarded mass and bit growth.

## Terminal sum

At \(h=H\), \(\log W-F(a)\) is polynomially bounded on retained lattice points. For \(n\in[A,2A]\) approximate \(\log(n!)\) by summing polynomial approximations to \(\log j\) over earlier dyadic ranges and \([A+1,n]\) by finite differences. Degree \(O_m(L+p+1)\) gives error \(2^{-p-O(1)}\) after summation. Scale by \(2^e\) with \(|e\log2-F(a)|\le2\) using guard bits, avoiding exact floor tests. Taylor expansion of the bounded exponential to relative \(2^{-p-6}\) takes polynomial degree. All polynomials have polynomial bit size by fixed dimension and common denominators. Sum exactly after clearing denominators via [De Loera et al., Lemma 3.1 and proof of Lemma 3.3(i)](https://arxiv.org/pdf/math/0410111#page=3), which allow growing unary degree. Combine positive scaled results to guard precision, dropping terms beyond \(p+\lceil\log_2(\#\text{leaves})\rceil+O(1)\) bits below the largest normalized exponent.
