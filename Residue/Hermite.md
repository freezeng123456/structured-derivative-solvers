# Positive Markov control, internal implementation

[hermite.hpp](hermite.hpp) uses the fixed caller-supplied tilt and includes all window, probability-table, forward and reverse work. It returns the **raw** tilted probability and log-parameter derivatives of the original coefficient. Inputs are positive on active sites in the Markov cone of [Control.md](Control.md). The caller includes saddle solution and log reconstruction in timings.

Write aᵢ=uᵢtᵢ, Vᵢ=vᵢtᵢ. In the forward recurrence use q=k−z, Q(q)=Pois(Aᵢ₋₁hᵢ;q), Z(z)=Pois(aᵢhᵢ;z), K(k)=Pois(Aᵢhᵢ;k). The binomial split is Q(q)Z(z)/K(k). Use the local residual mass H and three arrays Zⱼ(z)=Z(z)H(αᵢ−z−j) for j=0,1,2. The heat update and transpose are direct positive sums over m.

In reverse, carry a second suffix weight equal to the sum of suffix weights with one future degree lowered, each multiplied by its V. Start this array at zero. Apply the heat transpose to both suffixes and divide by K, obtaining R and W. For fixed q set Cⱼ=Σ_z R(q+z)Zⱼ(z) and Eⱼ=Σ_z W(q+z)Zⱼ(z). The two previous weights are Q C₀ and Q(E₀+VᵢC₁). With f=fᵢ₋₁ the four numerators before dividing by the final probability are

    b    sᵢ Σ_q Q f(q) C₁
    d    (dᵢtᵢ²/2) Σ_q Q f(q) C₂
    u    aᵢ Σ_q Q f(q) E₁
    v    Vᵢ Aᵢ₋₁ Σ_q Q f(q+1) C₁.

Indeed each Poisson count insertion lowers the corresponding degrees. In the last line one extra prefix endpoint chooses j<i with probability aⱼ/Aᵢ₋₁. Thus Aᵢ₋₁ f(q+1) is the sum over earlier single-degree decrements weighted by aⱼ. This avoids differences of nearly equal gradients and gives both endpoint zeros exactly.

All windows use H₀=56. Retain deviance ≤H₀ for genuine Poisson labels and ≤2H₀ for sums with jumps one and two. Hard degree caps are exact. Each omitted one-sided marginal tail is bounded by exp(−H₀) before size bias. For an incoming insertion account also for the extra endpoint by testing the affected prefix label tails one count earlier. Independent singleton and residual-loop variables give a factor ∏ cⱼ with cⱼ the smaller Poisson mode mass at j when bounding label omissions. Omit factor cᵢ for a local mass tail at i. These are absolute bounds. No uniform relative or floating-point certification is claimed.

With window width W and n sites, the work is O(nW²) and storage O(nW). Retained arrays contain Σᵢ(3|Z|+|Q|+|K|+|M|) doubles plus prefix f arrays. Temporary arrays are O(W) and setup scalars O(n). Use process peak memory for measurements.

The [small enumeration check](hermite_check.cpp) on one to four sites compares probability and every gradient against original edge-count enumeration. Maximum relative discrepancy was 2.7×10⁻¹⁵ in [the log](hermite_check.log). Address and undefined-behavior sanitizers also passed. This is an internal identity check only.
