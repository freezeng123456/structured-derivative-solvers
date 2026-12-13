"""Nine private blind inputs for the signed quadratic transfer test.

Rows use dimension 2, 4, 6. Columns use 1, 2, 3 interactions. Rotate
72, 84, 120 one step left per row. Case files are numbered in row order.
The seed comes from 32 OS random bytes drawn once before generation.

N and each total degree are uniform on their full allowed integer ranges.
Draw each support size uniformly, then a uniform subset and a uniform
positive composition on that subset. Reject duplicate interaction vectors.
Magnitudes use uniform grid points in the prescribed intervals, with
3*2**20 subdivisions for q/N and 2**20 for w, excluding zero. Signs are uniform
conditioned on both signs appearing in any vector of length at least two.
Compute c by exact balance. No solver output or development cases used.

Run in an empty output directory with python3 /path/to/generate.py.
Existing case files will never be overwritten.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import count
import json
from pathlib import Path

SEED = bytes.fromhex('785efe66856b2b2805b611a959253b962e658520cf33bee728ca20722894b174')
GRID = 1 << 20


def generate():
    counter = count()

    def draw(low, high):
        span = high - low + 1
        cutoff = (1 << 256) // span * span
        while True:
            raw = sha256(SEED + next(counter).to_bytes(8, 'big')).digest()
            x = int.from_bytes(raw, 'big')
            if x < cutoff:
                return low + x % span

    def signs(k):
        while True:
            vector = [2 * draw(0, 1) - 1 for _ in range(k)]
            if k == 1 or len(set(vector)) == 2:
                return vector

    def interaction(d, root):
        degree = draw(root // 2, 2 * root)
        k = draw(2, d)
        support = list(range(d))
        while len(support) > k:
            support.pop(draw(0, len(support) - 1))
        cuts = set()
        while len(cuts) < k - 1:
            cuts.add(draw(1, degree - 1))
        edges = [0] + sorted(cuts) + [degree]
        vector = [0] * d
        for i, l, u in zip(support, edges, edges[1:]):
            vector[i] = u - l
        return vector

    def pairs(values):
        return [[v.numerator, v.denominator] for v in values]

    for row, d in enumerate((2, 4, 6)):
        for col, r in enumerate((1, 2, 3)):
            e = (72, 84, 120)[(row + col) % 3]
            m = 1 << e
            n = [draw(m, 5 * m // 4) for _ in range(d)]
            q = [Fraction(s * v * draw(GRID, 4 * GRID), 128 * GRID)
                 for v, s in zip(n, signs(d))]
            w = [Fraction(s * draw(1, GRID), 64 * m * GRID) for s in signs(r)]
            a = []
            while len(a) < r:
                t = interaction(d, 1 << (e // 2))
                if t not in a:
                    a.append(t)
            c = [n[i] - 2 * q[i] - sum(w[j] * a[j][i] for j in range(r))
                 for i in range(d)]
            yield dict(N=n, q=pairs(q), w=pairs(w), c=pairs(c), a=a)


if __name__ == '__main__':
    for i, case in enumerate(generate(), 1):
        with Path(f'case{i:02d}.json').open('x', encoding='ascii') as out:
            json.dump(case, out, indent=2)
            out.write('\n')
