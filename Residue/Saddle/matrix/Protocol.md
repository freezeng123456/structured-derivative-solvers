# Frozen mixed-order comparison

Private research experiment. All input and software files stay local. Use python-flint 0.9.0 in isolated processes, assertions enabled. Record the solver manifest before generating any held-out instances.

## Fixed task

Given explicit symmetric rational Q, positive rational c and binary integer orders N, return natural logarithms of the raw derivatives
\[
 D^N(z^h\exp(c^Tz+z^T Qz/2))(0)
\]
for the empty mark, each singleton and each unordered pair in upper-triangular row order, including the diagonal. These are gradients in the monomial coefficients. Divide by two before taking the log for a diagonal matrix parameter. The output count is \((d+1)(d+2)/2\). Every timed solver must enclose every entry at radius and reference-adjusted absolute log error below \(2^{-b-2}\) and overlap the reference. This implies relative error below \(2^{-b}\) for raw values. Reference radii must be below \(2^{-b-25}\) before serialization.

Write \(n=\sum_i N_i\), \(E=\lfloor\log_2 n\rfloor\). Require \(82\le E\le 164\), every \(N_i\ge2\), \(1/3\le c_i\le 3\), and \(1/64\le n\max |Q_{ij}/(c_i c_j)|\le1/32\). Independent generation after freeze will choose rational data, counts, signs and positions. Use exactly these strata.

| File stems | Dimensions in order | Counts and matrix | Accuracy in bits |
|---|---|---|---|
| 01, 02, 03 | 2, 4, 7 | One large order, remaining orders 2 to 4, dense full rank | 92, 112, 125 |
| 04, 05, 06 | 2, 4, 7 | Same structural requirements on fresh data | 2E+2 with E at most 96 |
| 07, 08, 09 | 4, 10, 16 | Every order at least n/(2d), one shared nonzero normalized interaction | 112, 2E+2 with E at most 96, 125 |

For the six full-rank cases require both signs among entries and nonzero diagonals. For the three grouped cases require at least one of each sign across the cases. Only the first six cases test generic matrix rank. The one-large-order restriction enables the independent coefficient reference. The comparison cannot establish runtime for general full-rank matrices with many large orders.

## Measurement

The new solver is diffuse.py. Two controls are control/hermite.py and taylor.py. The unscored reference ref/reference.py uses integer central moments, binomial translation and scalar reversed polynomial division. The Taylor control shares the scalar log-series target and normalized row grouping with the reference. The Hermite control shares the saddle and determinant with the matrix solver. The formulas and analytic error bounds differ.

On each case run all three in separate processes, rotating order over three rounds. Within each process time one first and three fresh warm calls, with all grouping, preparation and gradients recomputed. Separate setup, evaluation and total times. Check repeat overlap and the first call against the reference. Peak RSS includes the interpreter, preparation, outputs and evaluation. It excludes reference calculations and process startup timing. No replacement cases or tuning after reveal. Report failures and count a timing win only when all compared methods pass.

To rerun, copy this directory, check both manifests with shasum, then use python3 -B race.py > runs.jsonl and python3 -B score.py runs.jsonl > measurements.csv in the copy.
