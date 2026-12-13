"""Independent tilted Gaussian/Hermite control for signed exponential quadratics.

Public setup/evaluate/solve return log D^N(z^b exp(c.z + z^T Q z/2))(0)
in arb balls for b ordered as 0, e_i, e_i+e_j (i<=j). Requires N_i>=2,
at most 64 normalized row types, total >=2**36, weighted row sums <=1/8,
and a successful weighted or unweighted Gaussian remainder test.
See Hermite.md for the separate Gaussian proof and error bound.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial, prod

from flint import arb, arb_mat, ctx


@dataclass
class State:
    prec: int
    lead: arb
    shifts: list
    same: list
    groups: list
    counts: list
    cov: list
    order: int
    error: arb


def _ball(q):
    return arb(q.numerator) / q.denominator


def _groups(case):
    n = case["N"]
    d = len(n)
    if not d or any(type(k) is not int or k < 2 for k in n):
        raise ValueError("positive integer counts >= 2 required")
    c = [Fraction(*x) for x in case['c']]
    if len(c) != d or min(c) <= 0:
        raise ValueError("positive c required")
    Q = case['matrix']
    T = [tuple(Fraction(*x) / c[i] / c[j] for j, x in enumerate(row))
         for i, row in enumerate(Q)]
    if len(T) != d or any(len(row) != d for row in T) or any(
            T[i][j] != T[j][i] for i in range(d) for j in range(i)):
        raise ValueError("symmetric matrix required")
    index = {}
    groups = [index.setdefault(row, len(index)) for row in T]
    totals = [0] * len(index)
    for v, g in zip(n, groups):
        totals[g] += v
    reps = [groups.index(g) for g in range(len(index))]
    rows = [[row[i] for i in reps] for row in index]
    if any(sum(abs(x)*v for x, v in zip(row, totals)) * 8 > 1 for row in rows):
        raise ValueError("weighted row norm exceeds 1/8")
    return c, groups, totals, rows


def _field(H, M):
    # Fixed point h = 1 + H (M/h) has Lipschitz constant <=2/9 on [3/4,5/4].
    size = len(M)
    h = [arb(1)] * size
    for _ in range(ctx.prec.bit_length() + 6):
        t = [v/x for v, x in zip(M, h)]
        residual = [1 - x + sum(w*y for w, y in zip(row, t))
                    for x, row in zip(h, H)]
        e = max(abs(x).upper() for x in residual)
        if e < arb((1, -ctx.prec + 14)):
            if not all(abs(x-1) < arb(1)/4 for x in h):
                break
            return [x + arb(0, 2*e) for x in h]
        a = [v/x for v, x in zip(t, h)]
        J = arb_mat([[(i == j) + w*a[j] for j, w in enumerate(row)]
                     for i, row in enumerate(H)])
        step = J.solve(arb_mat([[x] for x in residual]))
        h = [(x + step[i, 0]).mid() for i, x in enumerate(h)]
    raise ArithmeticError("failed Gaussian shift solve")


def _bound(d, m, rho, p):
    # Coefficient of v^(2p) in exp(A v/(1-v)), A = 2 + rho*r^2/3.
    # Average r^(2p) times this polynomial using the chi-square moments.
    z = arb(0)
    for j in range(1, 2*p+1):
        moment = sum(comb(j, k) * 2**(j-k) * (rho/3)**k
                     * prod(d+2*i for i in range(p+k)) for k in range(j+1))
        z += comb(2*p-1, j-1) * moment / factorial(j)
    return ((rho/m)**p * z * 11/10 + arb((1, -500))).upper()


def _prepare(case, b):
    n = case["N"]
    c, groups, M, rows = _groups(case)
    d = len(M)
    ctx.prec = max(M).bit_length() + b + 46 + len(n).bit_length()
    H = [[_ball(x) for x in row] for row in rows]
    h = _field(H, M)
    a = [v/x for v, x in zip(M, h)]
    R = [[w/h[i]/h[j] for j, w in enumerate(row)] for i, row in enumerate(H)]
    A = arb_mat([[(i == j) + v*x for j, (x, v) in enumerate(zip(row, M))]
                 for i, row in enumerate(R)])
    lam = max(sum(abs(x)*v for x, v in zip(row, M)).upper() for row in R)
    rho = (lam/(1-lam)).upper()
    if not rho < arb(1)/4:
        raise ArithmeticError("no Gaussian tail bound")
    cov = A.solve(arb_mat(R)).tolist()
    lead = sum(k*_ball(x).log() for k, x in zip(n, c))
    lead += sum(v*x.log() for v, x in zip(M, h))
    lead -= sum(x*(y-1) for x, y in zip(a, h))/2 + A.det().log()/2
    shifts = [(k/_ball(x)/h[g]).log() for k, x, g in zip(n, c, groups)]
    same = [(-arb(1)/k).log1p() for k in n]
    return State(ctx.prec, lead, shifts, same, groups, M, cov, 0, arb(0)), rho


def setup(case, b):
    state, rho = _prepare(case, b)
    d, m = len(state.counts), min(state.counts)
    n = sum(state.counts)
    if d > 64 or n < 2**36:
        raise ValueError("outside Gaussian remainder guard")
    # For any real symmetric C, a complex spectral square root has row norm
    # squared |C|_ii <= sqrt((C^2)_ii). This handles tiny individual counts.
    alt = (n*max(sum(abs(x).upper()**2 for x in row).sqrt().upper()
                 for row in state.cov)).upper()
    options = []
    if m >= 2**36:
        options.append((m, rho))
    if alt < arb(1)/4:
        options.append((n, alt))
    if not options:
        raise ValueError("neither Gaussian remainder guard applies")
    for p in (1, 2, 3):
        err = min(_bound(d, size, r, p) for size, r in options)
        if err < arb((1, -b-5)):
            state.order = p
            state.error = err
            return state
    raise ArithmeticError("sixth-order bound insufficient")


def _terms(M, degree):
    """Taylor of exp(sum_{k>=1} (-1)^(k+1) M_i x_i^(k+2) t^k/(k+2))."""
    # Enumerate the integer partitions of the degree, then the multiset of
    # coordinate colors used by parts of each size.
    d = len(M)

    def walk(remaining, part, coeff, powers):
        if not remaining:
            yield tuple(sorted(powers)), coeff
            return
        if not part:
            return
        for copies in range(remaining//part + 1):
            for inds in combinations_with_replacement(range(d), copies):
                values = Counter(inds)
                mon = powers + tuple(i for i in inds for _ in range(part+2))
                num = prod(M[i] for i in inds)
                den = (part+2)**copies * prod(factorial(j) for j in values.values())
                sgn = -1 if (part+1)*copies % 2 else 1
                yield from walk(remaining-part*copies, part-1, coeff*(sgn*num)/den, mon)

    return list(walk(degree, degree, arb(1), ()))


def _integrals(M, cov, p):
    """Wick moments against up to two insertion factors 1/(1+t*x_i)."""
    d = len(M)
    degree = 2*p-2
    core = [_terms(M, k) for k in range(degree+1)]

    @lru_cache(maxsize=None)
    def wick(indices):
        if not indices:
            return arb(1)
        i, rest = indices[0], indices[1:]
        if len(rest) == 1:
            return cov[i][rest[0]]
        z = arb(0)
        k = 0
        while k < len(rest):
            j = rest[k]
            l = k+1
            while l < len(rest) and rest[l] == j:
                l += 1
            z += cov[i][j]*(l-k)*wick(rest[:k]+rest[k+1:])
            k = l
        return z

    @lru_cache(maxsize=None)
    def integrate(extra):
        n = len(extra)
        acc = arb(0)
        for k in range(n % 2, degree-n+1, 2):
            for powers, coeff in core[k]:
                ind = tuple(sorted(powers+extra)) if extra else powers
                acc += coeff*wick(ind)
        return -acc if n % 2 else acc

    base = integrate(())
    singles = [sum((integrate((i,)*r) for r in range(1, degree+1)), base)
               for i in range(d)]
    pairs = {}
    for i in range(d):
        for j in range(i, d):
            value = singles[i] + singles[j] - base
            for k in range(2, degree+1):
                for a in range(1, k):
                    value += integrate((i,)*a+(j,)*(k-a))
            pairs[i, j] = value
    wick.cache_clear()
    integrate.cache_clear()
    return base, singles, pairs


def evaluate(state, b):
    ctx.prec = state.prec
    base, singles, pairs = _integrals(state.counts, state.cov, state.order)
    error = arb(0, state.error)
    def with_log(x):
        return state.lead + (x+error).log()
    vals = [with_log(base)]
    s = [with_log(x) for x in singles]
    q = {pair: with_log(x) for pair, x in pairs.items()}
    vals.extend(x+s[g] for x, g in zip(state.shifts, state.groups))
    for i, x in enumerate(state.shifts):
        for j in range(i, len(state.groups)):
            key = tuple(sorted((state.groups[i], state.groups[j])))
            v = q[key]+x+state.shifts[j]
            vals.append(v+state.same[i] if i == j else v)
    if not all(x.is_finite() and x.rad() < arb((1, -b-3)) for x in vals):
        raise ArithmeticError("log values or precision not certified")
    return vals


def solve(case, b):
    return evaluate(setup(case, b), b)
