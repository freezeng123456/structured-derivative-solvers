# Code & Mathematical Proof Audit — `structured-derivative-solvers`

**Audit Date:** 2026-12-13  
**Target Journals Assessed:** SISC (Primary), ACM TOMS (Secondary)  
**Overall Verdict:** **SISC Borderline / Needs Generalization Beyond Rank-One Positive Cuts & External SOTA Baselines**

## 1. Automated Integrity & Verification Checks
- `shasum -a 256 -c RESEARCH.sha256`: **PASS**
- `Residue/FROZEN.sha256`, `Residue/Saddle/matrix/FROZEN.sha256`, `Residue/Saddle/jump/FROZEN.sha256`: **ALL PASS**
- `score.py runs.jsonl | diff - measurements.csv` (`matrix` and `jump`): **EXACT MATCH (PASS)**
- Python syntax (`py_compile`, 43 files): **PASS**

## 2. Mathematical & Algorithmic Audit (`Residue/Method.md`)
- **Strengths:** The Poisson-splitting PGF identity $D^\alpha f(0) = \alpha! e^\Lambda t^{-\alpha} \Pr(D=\alpha)$ combined with exact transfer-matrix contraction across rank-one cuts and sublattice residue restriction (with character-sum aliasing bounds) is clever and mathematically sound for its restricted class.
- **Key Limitations:**
  1. **Highly Restricted Problem Class:** Requires **positive** parameters and **rank-one off-diagonal cuts** of $\exp(b^\top x + x^\top K x / 2)$. On signed high-degree interactions (`jump`), the specialized Hermite control won **all 9 of 9 comparisons**.
  2. **Unvalidated Multi-Large-Order Dense Regime:** Dense full-rank tests each had only *one* large derivative order; tests with many large orders used repeated rows collapsing to a scalar problem.
  3. **No Uniform Floating-Point Guarantee:** Uses a heuristic frozen window $H = 43 + 1.5n$ with no rigorous binary64 backward error bound, and computes bypass means with an $O(n^3)$ loop despite admitting an $O(n)$ prefix/suffix product.

## 3. Code & Experiment Audit
- **Hardware Lock-In:** The C++17 residue kernel requires Apple Silicon + Clang + Apple Accelerate (`build.sh`), preventing direct Linux/x86 reproduction.
- **Missing External Baselines:** Benchmarks only compare against internal Hermite/Taylor controls, not established AD/Taylor-mode libraries (JAX, ADOL-C, Arb/Flint).

## 4. Actionable Recommendations
1. Replace the $O(n^3)$ bypass-mean loop with $O(n)$ prefix/suffix products and add portable BLAS/Linux build support.
2. Validate on genuinely high-dimensional dense problems with *multiple* large derivative orders simultaneously, and benchmark against standard AD/Flint implementations.
