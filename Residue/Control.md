# Positive controls for repeated Gaussian coefficients

Internal analysis, no timing or numerical certification. Assume nonnegative parameters, work on active indices αᵢ>0, and choose t>0 near tᵢ(bᵢ+(Kt)ᵢ)=αᵢ. Let Sᵢ,Lᵢ,Eᵢⱼ be independent Poissons with means sᵢ=bᵢtᵢ, μᵢ=dᵢtᵢ²/2 and λᵢⱼ=uᵢtᵢvⱼtⱼ for i<j. Put Dᵢ=Sᵢ+2Lᵢ+Σ incident E. The coefficient is exp(Σ means) t^(−α) P(D=α). Its log derivatives with respect to log b,d,u,v are the conditional means of S,L,outgoing edges,incoming edges. The following work estimates use fixed n, comparable αᵢ of order N, fixed strictly positive parameters and a window parameter H. A Poisson window costs W=O(√(NH)+H) sites. Choose H by an error bound, not a fixed number of standard deviations.

## Direct Hermite control on the Markov cone

For rᵢ=vᵢ/uᵢ nonincreasing and dᵢ≥uᵢvᵢ put rₙ₊₁=0, δᵢ=rᵢ−rᵢ₊₁, Aᵢ=Σⱼ≤ᵢ uⱼtⱼ, hᵢ=Σⱼ≥ᵢ δⱼAⱼ and hₙ₊₁=0. Start with f₀(0)=1. Write pₐ for the Poisson mass of mean a. At site i use

    gᵢ(k) = E[fᵢ₋₁(k−Z) P(Sᵢ+2L'ᵢ=αᵢ−Z)],   Z ~ Bin(k,uᵢtᵢ/Aᵢ)
    fᵢ(l) = Σₘ p_{δᵢ Aᵢ²/2}(m) gᵢ(l+2m),       E L'ᵢ = (dᵢ−uᵢvᵢ)tᵢ²/2.

The answer is fₙ(0). For each j, sample Pois(δⱼAⱼ²/2) unordered pairs with endpoints independently drawn from indices ≤j proportional to uₖtₖ. Poisson splitting gives the desired off-diagonal rates and loop rates uᵢvᵢtᵢ²/2 before adding L'ᵢ. Conditional on a label k, the endpoints allocated to i therefore have the binomial law above. Equivalently this is polynomial multiplication and the heat operator in a rescaled monomial basis. Marginal k,l are compound Poisson with means hᵢAᵢ and hᵢ₊₁Aᵢ and jumps 1 or 2. Each one-sided tail at x is bounded by exp[−(x log(x/m)−x+m)/2] for mean m by convexity of exp(tJ) between J=0 and 2. Window omission costs at most the sum of marginal tails, so O(nW²) positive arithmetic and O(nW) memory suffice with a reverse traversal. H=O(log(N/ε)) suffices at balanced fixed parameters by the lattice local limit at the mean. Avoid gradient cancellation at dᵢ≈uᵢvᵢ by using shifted degrees if needed. A bounded extra factor in n is then required. If a residual variance or δ is negative this construction fails.

## Stronger all-positive Taylor control

At site i let A count edges ending at i, B those crossing i with neither endpoint i, and C those starting at i. Their local laws are independent Poissons, denoted pA,pB,pC. The incoming and outgoing cut labels are k=A+B and l=B+C. Given k, each available endpoint has destination probabilities proportional to vⱼtⱼ independently of its source. Hence the prefix constraints and the split A,B are conditionally independent. Let h(q)=P(Sᵢ+2Lᵢ=q)/cᵢ, where cᵢ is the smaller of the two Poisson mode masses, an upper bound. Set f₀(0)=1 and update

    p_{B+C}(l) fᵢ(l) = Σ_{a,z,c : z+c=l} pA(a)pB(z)pC(c) fᵢ₋₁(a+z) h(αᵢ−a−c).

The endpoint fₙ(0)=P(D=α)/∏cᵢ. All exact conditional arrays lie in [0,1]. The update contracts ℓ¹ weighted by the respective cut marginals. This follows by summing over l, using h≤1 and convolving pA and pB. Clip computed conditional arrays to [0,1] after marginal division. Clipping cannot increase error against the exact arrays. Absolute joint errors at each step then add, including marginal tails. This argument requires unthinned labels and does not justify clipping after residue acceleration.

* Fix Δ=l−k. The joint matrix diagonal at k is the convolution pB * [pA(a)pC(a+Δ)h(αᵢ−2a−Δ)]. Stream diagonals using O(nW² log W) FFT operations and O(nW) memory.
* Faster control when μᵢ=Θ(N). Periodize h with an even period P of order W covering the retained q range and both surrounding tails. Each periodic mass has Fourier coefficients exp[sᵢ(e^{iθ}−1)+μᵢ(e^{2iθ}−1)]/(Pcᵢ), θ=2πj/P. Keep only frequencies near 0 and π. Dropping all terms with μᵢ(1−cos 2θ)>H costs ≤exp(−H)/cᵢ uniformly. Aliasing is bounded by P(Sᵢ+2Lᵢ outside chosen period)/cᵢ. There are O(1+P√(H/μᵢ))=O(H) retained modes. Each factors h(αᵢ−a−c) into two exponentials. Correlate pA(a)e^{iθa} with fᵢ₋₁(a+z), multiply the result by pB(z), then convolve with pC(c)e^{iθc}. Zero-pad linear convolutions. Work is O(nHW log W) with O(nW) storage. For small μ use the actual frequency count or revert to the diagonal method. This is an arithmetic estimate, not a backward stability theorem for FFTs.

Apply the reversed conditional recurrence for suffix weights. Prefix and suffix on either side of a transition allow positive insertions a,c and shifted local masses sᵢh(q−1),μᵢh(q−2) for all gradients. Account for one-count shifts in tail bounds. Avoid differentiating tilt, numerical clipping or support decisions. For equal-accuracy tests include solving for t, cut distributions, coefficient reconstruction, gradients, allocations and peak memory. Report log error independently of relative coefficient error, since exp(Σ means−α·log t) may overflow and its logarithm incurs order-dependent rounding error.

A [three-site identity check](control_sanity.py) at one boundary point d₁=u₁v₁ agrees with direct enumeration to about 10⁻¹⁵ relative error for the unwindowed positive recurrences. See [Alias.md](Alias.md) for residue acceleration and its distinct error bounds.
