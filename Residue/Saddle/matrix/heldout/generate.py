"""Rebuild the private frozen inputs next to this script, using only Python 3."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from random import Random

# SHA-256 of the solver manifest supplied before the independent draw.
FREEZE = "1f46ade0a156ff88aa21797c0cf64012c759957b5eea71f6d67710c8fbfedd53"
SEED = "cad472f9a3d27aaa1d752c3721c82491ae02a0c1b15f9166c83311d71f49d4b9"
DIMS = (2, 4, 7, 2, 4, 7, 4, 10, 16)


def nonsingular(a):
    # Integer row operations. No floating-point rank decision.
    rows = [r[:] for r in a]
    for j in range(len(a)):
        pivot = next((i for i in range(j, len(a)) if rows[i][j]), None)
        if pivot is None:
            return False
        rows[j], rows[pivot] = rows[pivot], rows[j]
        for i in range(j + 1, len(a)):
            rows[i] = [rows[j][j] * u - rows[i][j] * v
                       for u, v in zip(rows[i], rows[j])]
    return True


def dense(rng, d):
    while True:
        a = [[0] * d for _ in range(d)]
        for i in range(d):
            for j in range(i, d):
                a[i][j] = a[j][i] = rng.choice((-1, 1)) * rng.randint(1, 127)
        if min(map(min, a)) < 0 < max(map(max, a)) and nonsingular(a):
            return a


def pair(x):
    return [x.numerator, x.denominator]


def draw(rng, index, d, sign):
    e = rng.randint(82, 96 if index in (4, 5, 6, 8) else 164)
    n = 2**e + rng.getrandbits(e)
    if index <= 6:
        orders = [rng.randint(2, 4) for _ in range(d - 1)]
        orders.insert(rng.randrange(d), n - sum(orders))
        a = dense(rng, d)
    else:
        lower = (n + 2*d - 1) // (2*d)
        spare = n - lower*d
        cuts = [0] + sorted(rng.randint(0, spare) for _ in range(d - 1)) + [spare]
        orders = [lower + b - a0 for a0, b in zip(cuts, cuts[1:])]
        a = [[sign] * d for _ in range(d)]

    c = []
    for _ in range(d):
        q = rng.randint(5, 53)
        c.append(Fraction(rng.randint((q + 2)//3, 3*q), q))
    peak = max(abs(t) for row in a for t in row)
    scale = Fraction(rng.randint(2048, 4096), 131072 * n * peak)
    matrix = [[pair(scale * x * y * t) for y, t in zip(c, row)]
              for x, row in zip(c, a)]
    return dict(N=orders, c=list(map(pair, c)), matrix=matrix)


def main():
    rng = Random(int(SEED, 16))
    signs = [-1, 1, rng.choice((-1, 1))]
    rng.shuffle(signs)
    source = Path(__file__).resolve()
    files = [source]
    for i, d in enumerate(DIMS, start=1):
        data = draw(rng, i, d, None if i <= 6 else signs[i - 7])
        path = source.with_name(f"{i:02d}.json")
        path.write_bytes((json.dumps(data, separators=(",", ":")) + "\n").encode())
        files.append(path)
    source.with_name("SHA256SUMS").write_bytes("".join(
        f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in files
    ).encode())


if __name__ == "__main__":
    main()
