# Structured high-order derivative solvers

**Private AI-assisted research prototypes · 13 December 2026.** The derivations, implementations and benchmarks have been checked internally. Priority and external validation remain open.

The main solver computes a high mixed derivative at zero of $\exp(b^\top x+x^\top Kx/2)$ and sensitivities to the input parameters. It exploits rank-one structure across every ordered off-diagonal cut, with positive parameters and repetitions. The [algorithm](Residue/Method.md) sums selected counts and returns a split logarithm of the derivative with logarithmic sensitivities. See the [error analysis](Residue/Alias.md), [reference review](Residue/ReferenceReview.md) and [prior work](Residue/Prior.md).

## Three distinct comparisons

| Test and evidence | Outputs passing | Timing result |
|---|---:|---|
| [Positive structured quadratics](Residue/README.md) · [paired results](Residue/comparisons.csv) | 262 of 262 | 8 of 14 wins. Median paired speed ratio 2.46× against the fastest eligible control. |
| [Weak dense quadratic interactions](Residue/Saddle/matrix/README.md) · [measurements](Residue/Saddle/matrix/measurements.csv) | 348 of 348 | The matrix solver won 7 of 9 comparisons with Hermite and Taylor. |
| [Signed high-degree interactions](Residue/Saddle/jump/README.md) · [measurements](Residue/Saddle/jump/measurements.csv) | 99 of 99 | The specialized Hermite control won all 9 comparisons. |

Counts refer to distinct requested outputs for each candidate. Inputs, precision and eligibility rules differ across the three experiments. Complete warm calls include fresh setup. The [residue protocol](Residue/Protocol.md) and [raw runs](Residue/raw.jsonl) retain small cases where the controls won.

The dense full-rank tests each had one large order. Tests with many large orders used repeated rows that reduce to a scalar problem. The combined regime remains unvalidated. Use [checked.solve](Residue/Saddle/matrix/checked.py) for new dense inputs. It checks symmetry before grouping. The recorded benchmark already checked the full matrix in its driver.

## Verify the records

From the repository root, use Python 3.12, a POSIX shell and `shasum`. These commands verify the frozen manifests and reproduce the two Python timing tables from stored runs.

```sh
(cd Residue && shasum -a 256 -c FROZEN.sha256)
for suite in matrix jump; do
  (cd "Residue/Saddle/$suite" &&
   shasum -a 256 -c FROZEN.sha256 &&
   python3 -B score.py runs.jsonl | diff - measurements.csv)
done
```

No output from `diff` means the tables matched. To repeat the numerical checks, use a disposable copy with assertions enabled and `python-flint==0.9.0`. For example, run `python3 -B Residue/Saddle/matrix/sanity.py`. The [matrix protocol](Residue/Saddle/matrix/Protocol.md) and [signed protocol](Residue/Saddle/jump/Protocol.md) cover full reruns.

The compiled residue kernel requires Apple silicon, Clang with C++17 and Apple's Accelerate framework. Run `sh build.sh` followed by `./evaluate residue < heldout/case10.txt` inside `Residue/`. The [output convention and rerun instructions](Residue/README.md) also cover recalculating the references and scores. Timing ratios are specific to the recorded machine and workloads.
