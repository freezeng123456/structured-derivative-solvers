# Fourier–Taylor control

Internal implementation of the positive transfer in [Control.md](Control.md), using binary64 and Accelerate. Call `saddle(x)`, then `Result y=taylor(x)`. The result contains the raw tilted mass and conditional counts in the order specified by [common.hpp](common.hpp). The caller handles log reconstruction. Build with `clang++ -std=c++17 -O3 ... -framework Accelerate`. The comparators should share the saddle and reconstruction conventions.

## Transfer and derivatives

Use centered coordinates for the Poisson masses A, B, C. In these formulas a, z, c are offsets from their respective integer modes. Shift the input and output labels by the corresponding sums of modes. Set q₀ to αᵢ less the modes of A and C. For a Fourier mode θ of h, put

    U(z) = Σₐ pA(a) exp(iθa) F(a+z)
    V(z) = Σc pC(c) exp(iθc) G(c+z)
    r = exp[s(exp(iθ)−1)+μ(exp(2iθ)−1)−iθq₀] / (P cᵢ).

The forward joint array adds r times the convolution of pB U and modulated pC. Divide by the next cut law and clip. Suffixes exchange A with C. In the backward pass contract the stored prefix with the suffix. Write ⟨U,V⟩=Σz pB(z)U(z)V(z) without conjugation. Per mode the singleton and loop insertions are r⟨U,V⟩ times s exp(iθ) and μ exp(2iθ). The two edge insertions are r exp(iθ) times E[A]⟨U(·+1),V⟩ and E[C]⟨U,V(·+1)⟩. These are Poisson size-bias identities in the original coordinates. Endpoints use direct contractions. The FFT length is a multiple of P, so a modulation only shifts a precomputed spectrum. The padded domain covers both the retained cut and the full support of the corresponding sum, including one shift.

When Σs < .2, split the two cut arrays by parity and pair θ with θ+π before contraction. Odd masses use a cancellation-safe evaluation of 1−exp(−2s exp(iθ)). A one-step local degree shift reverses the parity selection. For a size-biased edge, the cut label itself already includes the shift. A parity mismatch between a cut and the sum of processed degrees requires an odd local singleton count somewhere. At site i the normalized odd mass is at most sinh(sᵢ), since the loop mode mass divided by cᵢ is at most exp(sᵢ). Thus a valid conditional cap is Σ sinh(sᵢ) ≤ sinh(Σs). Endpoints always use paired modes.

## Truncation and checks

The fixed exponent H is 51. Each Poisson window includes the central deviance ≤ H and an upper shift. Discarding modes with decay exponent above H costs at most exp(−H)/cᵢ in local sup norm. The power-of-two period is chosen using the marginal event Dᵢ = αᵢ + jP for nonzero j, allowing two counts for size bias. For an exact saddle the two tails together cost at most 2 exp(−H)/cᵢ after averaging over incident Poissons, by the jump-two Chernoff bound. This is a weighted bound. It does not claim that every local h near the edge of a window is pointwise accurate. Conditional clipping and the weighted contraction permit additive propagation of forward probability errors. No uniform relative or floating-point error certificate is claimed.

[taylor_check.cpp](taylor_check.cpp) computes an independent dense reference by differentiating the full tilted generating function coefficient by coefficient. The 15 deterministic development cases in [taylor_check.log](taylor_check.log) have n=1,…,5, singleton bases .67, .00003 and .013, degrees 10–25. The largest observed relative errors were 6.0×10⁻¹⁵ for the mass and 1.4×10⁻¹⁵ across the conditional counts. The reference is also binary64 on this arm64 host. [Initial log](taylor_check_initial.log) preserves the same check before adding the odd conditional cap. These are implementation checks only.
