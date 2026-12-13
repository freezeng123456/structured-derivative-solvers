# Independent internal audit of Poisson fiber sampling

**Verdict.** The proposed character argument works under a fixed residual bound. The count is a count of candidate lattice points. An operation count with only elementary functions needs a separate treatment of factorials and of obtaining integer parts. All error bounds here concern exact real arithmetic, with positive terms optionally evaluated to prescribed relative accuracy. They do not certify machine precision stability.

## Precise claim

Fix a nonnegative integer matrix A with d rows, m nonzero columns and rank q. Discard any zero columns by summing out their independent probabilities. For independent Poisson counts with means λᵢ > 0, take β integral with ‖Aλ − β‖₁ ≤ B, with B fixed. For 0 < ε < 1 the construction below returns a relative ε approximation to P = Pr(AY = β), or exact zero if infeasible. It inspects at most O_{A,B}((1 + log(1/ε))^{m−q}) candidates. Writing O_A alone assumes B is bounded in terms of A. The construction does not find an appropriate tilt for a given input. The proof treats that as a hypothesis.

Let S denote the indices with λᵢ ≥ 1 and T the remaining indices. Select independent pivot columns greedily in decreasing order of λ, breaking ties arbitrarily. Write U for the high pivots, V for the rare pivots, F = S ∖ U and G = T ∖ V for the free indices. The pivot values, if consistent, are uniquely determined by the free integer values. Reject any negative, nonintegral or inconsistent completion. For j in F there are bounded integers cᵢⱼ and a single integer Δ ≥ 1 depending only on A such that

    Δ aⱼ = ∑_{i∈U} cᵢⱼ aᵢ,       cᵢⱼ ≠ 0 ⇒ λᵢ ≥ λⱼ.

This follows at the moment each dependent column is skipped. Take a common multiple of all nonzero absolute square minors of A. In particular a free high column never needs a rare pivot.

## A relative lower bound even for arbitrarily rare compulsory counts

Assume feasibility and set M = max ∏_{i∈T} λᵢ^{yᵢ} over nonnegative integer solutions y. This maximum is only used for analysis. Put u = floor λ and b = β − Au. In each orthant take a coordinatewise minimal absolute displacement solving A(y − u) = b below the given displacement. This gives another feasible point because its coordinates lie between u and y. It cannot decrease the rare product, since uᵢ = 0 on T. The minimal displacements are uniformly bounded because ‖b‖∞ ≤ B + ‖A 1‖∞ and there are finitely many orthants.

For an effective bound set K = max(1, ⌈B + ‖A 1‖∞⌉) and D = (m+1)d! K^d. For a fixed sign pattern σ, append −b to the matrix A diag(σ). A minimal displacement gives v = (|y−u|,1) in this nonnegative kernel with no nonzero proper integer kernel subvector. Indeed, if a subvector has last entry one, remove its complement, and otherwise remove the subvector itself. Any nonnegative real kernel vector is a sum of at most m+1 positive multiples of primitive nonnegative integer kernel generators of minimal support. To see this, choose a minimal nonempty support within the current support, subtract as much of its generator as possible and iterate with strictly smaller support. On a minimal support the kernel is one-dimensional, since otherwise a perturbation could make one component zero while retaining a nonzero nonnegative vector. Signed minors of independent rows therefore give an integer generator with all entries ≤ d! K^d in absolute value, including the single zero-column case. Each multiplier is < 1 unless v itself is a generator, by the integer subvector property. This proves the bound D. Applying this to a maximizing solution gives an anchor y* within D of u and attaining M.

Define L = D + 2 + m max(1, Δ, max |cᵢⱼ|). For free high j with λⱼ ≥ L², add independently tⱼ(Δeⱼ − ∑_{i∈U} cᵢⱼ eᵢ) to y*, with 0 ≤ tⱼ ≤ floor √λⱼ, integers. Every affected coordinate i has λᵢ ≥ L² and lies within L√λᵢ of λᵢ, hence is nonnegative. The other coordinates stay feasible and high ones also obey the same distance bound. There are at least L^{−|F|} ∏_{j∈F}√λⱼ distinct resulting points.

For λ ≥ 1 and n ≥ 0 within L√λ of λ, p_λ(n) ≥ c_L /√λ. For example the modal mass is ≥ 3/(20√λ) by Chebyshev. Above the mode, the ratios λ/(floor λ + k) give a total loss at most exp((L+1)(L+2)/2). Below the mode for λ ≥ 4(L+1)² the ratios are ≥ 1 − L/√λ, giving a loss at most exp(2L²). At smaller λ one can use p_λ(n) ≥ exp(−4(L+1)²)/⌈6(L+1)²⌉!. Each point has rare probability ≥ e^{−m} M/(D!)^m. Multiplying by the number of points gives

    P ≥ c_{A,B} M W,              W = ∏_{i∈U} λᵢ^{−1/2}.                  (1)

The extra multiplicity in F is essential. A single anchor's probability loses that factor.

## Thinning before truncation

Let h ≥ 1, and for j in F set rⱼ = 1 + Δ floor(√(λⱼ/h)/Δ). Thus gcd(rⱼ,Δ) = 1, rⱼ ≍_A max(1,√(λⱼ/h)), and rⱼ > 1 implies rⱼ ≤ 2√(λⱼ/h). Use one arbitrary residue sⱼ modulo each rⱼ and multiply the sum by R = ∏_{j∈F} rⱼ. Denote the resulting infinite sum on the fiber by Pₛ.

Fix rare counts z admitting some high completion. For a character tⱼ = 2π kⱼ/rⱼ, the high contribution to the coefficient at β − A_T z, twisted by exp(i∑_{j∈F}tⱼYⱼ), has modulus bounded by the normalized integral over the d-torus of exp(−E), where

    E = ∑_{i∈U} λᵢ f(aᵢ·θ) + ∑_{j∈F} λⱼ f(aⱼ·θ+tⱼ),      f(x) = 1 − cos x.

This follows by Fourier inversion of the independent Poisson generating functions. For each j use |1−exp(ix)|² = 2f(x), the chord triangle inequality, the integer column relation and Cauchy–Schwarz, obtaining

    λⱼ f(Δ tⱼ) ≤ (Δ²+∑ᵢcᵢⱼ²) [λⱼ f(aⱼ·θ+tⱼ) + ∑_{i∈U} λᵢ f(aᵢ·θ)].

Only indices with cᵢⱼ ≠ 0 are needed before replacing λⱼ by λᵢ. Thus E ≥ ½∑_{i∈U} λᵢ f(aᵢ·θ) + c_A ∑_{j∈F} λⱼ f(Δtⱼ). Independent pivot columns push Haar measure to uniform product measure on their phase torus. Indeed every nonzero integer combination of these columns is nonzero, so every nonconstant character integrates to zero. The integral of the first factor is ≤ C_A W by 1−cos x ≥ 2x²/π² on [−π,π].

Only feasible z contribute and ∑_{feasible z} p_T(z) ≤ M ∑_{z≥0}1/∏ zᵢ! = e^{|T|} M. Multiplication by R cancels the denominators in the residue character expansion. The trivial character contributes P. For each nontrivial coordinate multiplication by Δ permutes residues and λⱼ f(2πℓ/rⱼ) ≥ 2h min(ℓ,rⱼ−ℓ)². Summing the nontrivial characters therefore gives

    |Pₛ−P| ≤ C_A M W [(1+2∑_{k≥1} exp(−2c_A h k²))^{|F|}−1]
           ≤ C′_A M W exp(−c′_A h).                                    (2)

Restricting the rare sum to feasible completions before estimating it is critical. Widening it to all rare counts at the start would lose M.

## Truncating the weighted grid

Retain 0 ≤ yⱼ ≤ h for j in G and |yⱼ−λⱼ| ≤ √(h λⱼ)+h for j in F, with nonnegative counts throughout. A useful elementary pointwise bound for λ ≥ 1 is

    p_λ(n) ≤ C λ^{−1/2} exp(−c min((n−λ)²/λ, |n−λ|)).

Write a Poisson count as the sum of two independent Poisson counts with mean λ/2. At least one count differs from its mean by ≥ |n−λ|/2. Apply the usual exponential Markov bound to that count and the Fourier supremum bound C/√λ to the other. For instance using t = min(|n−λ|/(2λ),1) and e^{±t}−1∓t ≤ t² gives exponent at most −min((n−λ)²/(8λ),|n−λ|/4).

For a free high progression of stride r ≤ 2√λ, the r-weighted sum of this envelope is uniformly bounded, even with c halved. Compare on either side of the mode with the integral plus one maximal summand per side. The integral of exp(−c min(x²/λ,|x|)/2) on the line is O(√λ). Outside the indicated window the other half of the exponent gives exp(−ch/2). For fixed feasible rare z and high free values there is at most one high pivot completion and its probability is bounded by C_A W. Summing the progression bounds and using the rare factorial estimate from (2) handles any high free tail. A rare free tail costs at most C_A M W exp(−h) by 1_{zⱼ>h} ≤ exp(zⱼ−h) and ∑_{n≥0} e^n/n! = exp(e). This bounds the entire weighted discarded mass by C_A M W exp(−c_A h).

By (1) and (2) choose h ≥ C_{A,B}(1+log(1/ε)) large enough to make the combined grid error ≤ εP/2. There are O_A(h) choices for each free coordinate. The number of candidates is O_{A,B}((1+log(1/ε))^{m−q}). For P > 0 the retained sum is positive. For P = 0 every candidate fails. No feasibility oracle or knowledge of M is needed. Empty products also cover all-rare, all-pivot and full-column-rank cases.

## Shifted targets, evaluation and limitations

For β − aⱼ a common grid in y for the original fiber works via the insertion yⱼ/λⱼ. The bijection y′ = y − eⱼ maps yⱼ ≥ 1 to the neighboring fiber. Its free progression, if affected, is translated by one, and (2) is independent of the residue. Enlarge each original free window by one on the upper side to contain the translated target's basic window. Include B + maxⱼ ‖aⱼ‖₁ in the constants. This gives simultaneous relative error for each positive shifted probability, with exact zeros for impossible targets. It gives absolute error at most ε(P(β−aⱼ)+P(β)) for the derivative in λⱼ of P(β). Relative accuracy of a cancellation is a separate condition.

The sample bound assumes integer grid indexing and exact feasibility arithmetic. To implement individual weights with elementary functions, for small n form n! directly. For n ≥ 2k the log Stirling expansion through the term indexed k−1 has absolute remainder bounded by |B_{2k}|/[2k(2k−1)n^{2k−1}] ≤ 4(2k−2)!/[(2π)^{2k}n^{2k−1}] using the usual positive-real Stirling bound. Taking k = O(1+log(m/ε)) suffices. This elementary implementation adds O(k) operations per evaluated coordinate, plus coefficient setup, unless factorial or log-gamma is treated as a primitive. With fixed A the constants in this proof can be very large. Neither a sharp arithmetic bound nor a practical floating-point method follows from the sample count alone.
