# Positive stride review

Independent internal check. Only existing development inputs were used, without timings.

**Verdict.** At fixed dimension with fixed strictly positive parameters, comparable degrees Θ(N) and |E D−α|=O(√N), the compressed kernel takes bounded arithmetic and storage as N increases at fixed **relative** tolerance for the coefficient and nonzero logarithmic gradients. This is an exact-arithmetic result. The constants depend on parameters. Floating-point errors and the absolute error of a large derivative require separate analysis.

## Missing singleton estimate

Both tree arguments in [Alias.md](Alias.md) check out. Site::local also thins singletons. Put h(q)=P(S+2L=q), a the odd singleton stride, ρ=(4/s+2/μ)⁻¹, j=exp(−μ/2) I₀(μ/2), and c the mode mass of Pois(μ). Uniformly in q and residue, the scaled, windowed local mass differs from h by at most

    e = j [τ(ρ,a)−1] + c Σ_k exp[−I(k;s)] τ(k,a).

Use the first omitted integer on each side of the window before aligning residues, skipping empty tails. For character β apply weighted Cauchy to |1−exp(2iβ)| ≤ 2|1−exp(i(β+θ))|+|1−exp(2iθ)| with s and half the loop mean. Integrate the other half, then permute characters by doubling modulo a. For each tail, bound the loop mass by c and tilt S to k, retaining the singleton residue factor. Odd a also justifies the parity start and step of two.

After the alias and edge-window bounds with exact local masses, product expansion and the scaled residue bound give an additional error at most

    ∏_{e∈T} τ(λ_e,r) · [∏ᵢ(cᵢ+eᵢ) − ∏ᵢ cᵢ].

Poisson count insertion shifts targets and affected cutoffs by one count after factoring out the mean. The window padding covers these shifts. The transition scales 1, r² and r multiply to r^(2n−3) for n≥2. The two conditional messages already include both marginal divisions, so the inserted joint transition needs none.

## Relative scale

Here λ,μ are Θ(N) and s is Θ(√N). Keep every edge within one standard deviation, then each singleton within one standard deviation with the parity required by its remaining degree. These restrictions each have probability bounded below by a positive constant by Stirling’s formula. Each required loop is within O(√N) of its mean with mass Ω(N⁻¹ᐟ²). This also holds after any one-count shift. Thus probabilities are Ω(N⁻ⁿᐟ²), matching the loop bounds. For sufficiently large N at fixed H the tilted tail rates are comparable to the original rates. The first exponent and Gaussian tail estimate give relative error O(exp(−H)). The implicit constant does not certify the executable’s heuristic H.

The strides scale as √(N/H) and N¹ᐟ⁴/√H. Each grid retains O(H) entries. The kernel takes O(nH³) operations and O(nH²) storage plus O(n³) bypass setup. Tilt computation is separate. A fixed relative saddle residual need not imply O(√N) absolute residual for unbounded N. For α=Nγ+O(√N), precomputing wᵢ(Kw)ᵢ=γᵢ gives a sufficient tilt √N w.

## Development evidence

Saddle integer overflow, cut mass underflow and signed table-size products were reported and guarded during review. The split logarithm includes factorials and all normalizing means. Retain its low component for comparisons.

Four enumeration and fifteen dense-recurrence inputs gave maximum probability and gradient relative discrepancies below 6.3·10⁻¹⁵. On eight compressed smoke.cpp rows, a finer odd cut stride with unit singleton stride differed by at most 2.0·10⁻¹⁵ in probability and 1.58·10⁻¹³ in nonzero gradients. Removing only singleton thinning on the two affected rows changed both by less than 9·10⁻¹⁶. These last comparisons share code and test consistency. The two-site diagnostic reproduced the weak-singleton even-stride bias.
