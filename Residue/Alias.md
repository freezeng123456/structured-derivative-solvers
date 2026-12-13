# Audit of residue thinning

Internal derivation. Notation and tilting as in [Control.md](Control.md). Assume n≥2 after removing zero degrees. Write Oᵢ,Cᵢ for outgoing and incoming totals. Choose arbitrary residue targets for all O₁,…,Oₙ₋₁,C₂,…,Cₙ₋₁ modulo r. Denote this event by R, and put d=2n−3. The last column sum is fixed modulo r by conservation. Cut counts Fᵢ=Σⱼ≤ᵢ(Oⱼ−Cⱼ) and bypass counts Bᵢ=Fᵢ₋₁−Cᵢ obey Oᵢ=Fᵢ−Bᵢ and Cᵢ=Fᵢ₋₁−Bᵢ. Thus R retains one residue per F₁,…,Fₙ₋₁,B₂,…,Bₙ₋₁. The proposed estimator before windowing is rᵈ P(D=α,R).

## A finite absolute bound

Take a spanning tree T of the bipartite graph with edges Rᵢ–Cⱼ for i<j. Use the path C₂,R₁,C₃,R₂,…,Cₙ,Rₙ₋₁, so edge lengths are 1 and 2 and each physical index i has incidence count tᵢ≤4. A better tree can be chosen for unequal rates. Fix 0<η<1. Define

    J = ∏ᵢ exp(−(1−η)μᵢ) I₀((1−η)μᵢ),
    τ(x,r) = Σ_{h=0}^{r−1} exp(−2x sin²(πh/r)),
    ρᵢⱼ = [4/λᵢⱼ + tᵢ/(ημᵢ) + tⱼ/(ημⱼ)]⁻¹.

For odd r, uniformly in the targets and degree vector,

    |rᵈ P(D=α,R) − P(D=α)| ≤ J [∏_{e∈T} τ(ρₑ,r) − 1].                 (1)

Indeed expand the residue indicator in characters with edge phases βᵢⱼ=2π(hᵢ+kⱼ)/r and kₙ=0. The tree edge phases coordinatize the characters bijectively by solving along T from Cₙ. The zero character contributes the desired probability. In the degree Fourier integral write z=βᵢⱼ+θᵢ+θⱼ. For L(x)=|1−exp(ix)| the triangle inequality gives L(2βᵢⱼ)≤2L(z)+L(2θᵢ)+L(2θⱼ). Weighted Cauchy and L²(x)=2(1−cos x) imply

    λᵢⱼ(1−cos z) + Σ_{a=i,j} (ημₐ/tₐ)(1−cos 2θₐ) ≥ ρᵢⱼ(1−cos 2βᵢⱼ).

Sum over tree edges. Integrating the unused loop fractions gives J. Dropping other nonnegative costs and permuting odd-modulus residues by doubling proves (1). Even moduli can incur a parity alias when singletons are weak.

## A sharper bound for appreciable singleton rates

For any r choose 0<g<π and define

    ρ'ᵢⱼ = [1/λᵢⱼ + (tᵢ/(ημᵢ)+tⱼ/(ημⱼ))/(4cos²(g/2))]⁻¹,
    δᵢ = min{2sᵢ, sᵢ(1−cos g)+ημᵢ(1−cos 2g)}.

The right side of (1) may be replaced by

    J [∏_{e∈T} τ(ρ'ₑ,r) − 1 + ∏_{e∈T} τ(λₑ,r) Σᵢ exp(−δᵢ)].           (2)

Inside |θᵢ|≤g for every i use L(β)≤L(z)+L(θᵢ)+L(θⱼ) and L(θ)≤L(2θ)/(2 cos(g/2)). Outside that cube the singleton plus allocated loop cost at an offending index is at least δᵢ by concavity in cos θᵢ. Sum all tree characters first. For any shift a the sum of exp[−x(1−cos(2πh/r+a))] over h is maximized at a=0, since exp[x cos θ] has nonnegative Fourier coefficients. A union bound gives the last term. This avoids an rᵈ loss.

For λ,μ≥M and η=.8, the path yields ρ≥M/14 and ρ'≥M/3.61 at g=.4. The first nonzero term has exponent approximately 2π²ρ/r², or 2π²ρ'/r². For an exponent of 35 these estimates suggest r about .20√M and .395√M, respectively. These are starting points only. Evaluate finite sums using log1p on off-zero terms and expm1 on their accumulated logarithms. The relevant comparison is against the actual probability. A tiny singleton rate can make (2) uninformative. For fast rigorous tail bounds on τ, h≤r/2 implies 2 sin²(πh/r)≥8h²/r², so the omitted part after h=H is bounded by 2 exp[−8x(H+1)²/r²]/(1−exp[−8x(2H+3)/r²]).

## Windows and gradients

For any label X summing a subset U of edges with mean m>0, a one-sided cutoff at k on the appropriate side of m gives

    rᵈ P(D=α,R,X in tail) ≤ ∏ᵢ cᵢ · exp[−I(k;m)] · ∏_{e∈T} τ(λₑ (k/m)^{1[e∈U]},r),
    I(k;m)=k log(k/m)−k+m.

Use the limit at k=0. Condition on edges and bound the independent singleton-plus-loop masses by cᵢ. Exponentially tilt the edges in U by k/m, then bound the tilted residue mass by the character sum retaining only tree costs. Union over omitted labels. For the unnormalized gradient with one count Y inserted, Poisson size bias is exactly E[Y] times the same event with that count incremented by one. Shift degree, residue and affected cutoffs accordingly, and sum for row or column totals. The alias inequalities are shift invariant. For an estimated probability p̂ with combined absolute error E<p̂, relative error is ≤E/(p̂−E), and gradient ratios need numerator and denominator intervals. These bounds cover thinning and truncation only. Floating-point saddle reconstruction, probability evaluation and accumulation require separate checks.

## Floating-point guard for conditional arrays

At an internal forward step conditioned on Fᵢ=l, the previous incoming count A of edges ending at i is Poisson of mean a. Independently, the bypass B given l is Bin(l,p), p=E[B]/E[Fᵢ]. The two residues fix B and A=Fᵢ₋₁−B separately. Allocate r² to this step, r to the final incoming count and no factor to the first step. With h≤1 from Control.md the forward sup norm on the retained labels grows at most by

    τ(a,r) · max_{l retained} τ(l p(1−p),r).

Indeed |1−p+p exp(iθ)|ˡ≤exp[−l p(1−p)(1−cosθ)]. Omit absent factors at endpoints. This gives a clipping threshold and an error growth factor for the windowed arrays. Backward conditional arrays obey the reversed statement. The threshold may exceed one and can become loose near zero labels.

A focused [two-site check](alias_sanity.py) at λ=μ₁=μ₂=128, both singleton rates .0001, both degrees 384, found relative bias .99999998 for r=4 and 3.47·10⁻⁸ for r=5. At singleton rates 32 and degrees 416, r=8 had bias 2.36·10⁻¹² within bound (2). This is a parity diagnostic, not a benchmark.
