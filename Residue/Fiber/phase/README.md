# Two exact checks of phase-aware thinning

Private internal checks of [PhaseCrit](../PhaseCrit.md) with the padded windows in [Theorem §3](../Theorem.md). Run `python3 check.py` (Python 3.9+, standard library) to reproduce [results.csv](results.csv). [The script](check.py) clears a common denominator and sums Gaussian integers. Decimal rounding is confined to display.

Errors below are divided by each output’s own sum of absolute terms \(S\).

| Case | Stride | Value error | Largest gradient error |
|---|---:|---:|---:|
| Sign, \(n=361,h=20\) | 4 | ≈1 | ≈1 |
| Sign | 7 | 0.0203907 | 0.0209158 |
| Forced rare, \(h=64\) | 5 | 0.9999982 | 0.9999982 |
| Forced rare | 9 | 0.00127798 | 0.00128119 |

For the sign example the full value is zero. The four gradients are \((J,-J,-J,-J)\) with \(J=-n!\,n(-1)^{(n-1)/2}\binom{n-1}{(n-1)/2}\), by extracting degree \(n-1\) in \((1-x^2)^{n-1}(1+x)\).

For the second test put \(M=1024\) and take
\[
 A=\begin{pmatrix}1&1&0&0&0\\2&0&1&1&0\\0&0&0&1&2\end{pmatrix},\quad
 \alpha=(2M,3M+1,3),\quad
 c=\left(\frac{-1431+1040i}{1769},1,M,i2^{-80},1/2\right).
\]
Tilt \((M,1,1)\) gives means \((M,M,M,2^{-80},1/2)\). Feasibility forces \((y_4,y_5)=(1,1)\) or \((3,0)\). With pivots \(1,2,5\) and \(\Delta=4\), the relation \(4a_3=2a_1-2a_2\) gives \(x_3\approx0.20004624\). Rational arctangent bounds certify \(u=1/5\), activating rule 3.

All nine gradient insertions agree exactly with separate sums on \(\alpha-a_j\) retaining \(\alpha!\), both in full and on each translated grid. Keeping the old residue for the free high derivative changes the original-stride estimate by more than \(S\) in each case.

The second true value has magnitude \(5.19\times10^{-236}S\). Neither example establishes relative accuracy, asymptotic constants, or floating-point stability.
