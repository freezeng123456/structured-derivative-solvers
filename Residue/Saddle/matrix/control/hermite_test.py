"""Public toys only. Exact small integer recurrence and an independent contour check."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import prod, log2
from flint import arb, acb, ctx

import hermite as h


def encode(x):
    return [x.numerator, x.denominator]


def toy(n, A, den):
    c = [F(i+5, i+3) for i in range(len(n))]
    mat = [[encode(x*y*z/den) for y,z in zip(c, row)] for x,row in zip(c, A)]
    return dict(N=n, c=list(map(encode, c)), matrix=mat)


def targets(case):
    n = case["N"]
    c = [h._ball(F(*x)) for x in case["c"]]
    for r in range(3):
        for extra in combinations_with_replacement(range(len(n)), r):
            k = list(n)
            falling = 1
            for i in extra:
                falling *= k[i]
                k[i] -= 1
            lead = arb(falling).log() + sum(v*x.log() for v, x in zip(k, c))
            yield tuple(k), lead


def exact(case, A, den):
    # Integer-scaled recurrence for the derivative with singleton rates 1.
    @lru_cache(None)
    def rec(k):
        total = sum(k)
        if not total:
            return 1
        i = next(i for i,v in enumerate(k) if v)
        m = list(k)
        m[i] -= 1
        z = rec(tuple(m)) * (1 if total % 2 else den)
        for j, v in enumerate(m):
            if v and A[i][j]:
                m[j] -= 1
                z += v*A[i][j]*rec(tuple(m))
                m[j] += 1
        return z
    vals = [lead + arb(rec(k)).log() - (sum(k)//2)*arb(den).log() for k,lead in targets(case)]
    rec.cache_clear()
    return vals


def local_check(A):
    rows = []
    for m in (16, 32, 64):
        n = [m+i for i in range(len(A))]
        den = 96*m
        case = toy(n, A, den)
        state, _ = h._prepare(case, 130)
        truth = exact(case, A, den)
        errs = []
        for p in (1, 2, 3):
            # Deliberately outside the certificate. Compare only the series values.
            state.order = p
            z = h.evaluate(state, 130)
            errs.append(max(float(abs(x-y)) for x,y in zip(z, truth)))
        rows.append(errs)
        print("integer recurrence, groups", len(state.counts), "m", m, "max errors", *("%.6g"%x for x in errs))
    for p in range(3):
        observed = log2(rows[0][p] / rows[-1][p])/2
        assert abs(observed-(p+1)) < .35, (observed, p+1)


def contour(M, H, order):
    # Ordinary one-dimensional Cauchy integral for exp(z + lambda*z^2/(2M)).
    # Center at w=M/H. Real exponent <= -x^2/10 out to pi sqrt(M).
    w = M/H
    G = M-w
    def callback(x, analytic):
        z = x*acb(0, 1)/arb(M).sqrt()
        return (z*z*(w*z.hypgeom_1f1(1,3)/2 + G*(2*z).hypgeom_1f1(1,3))
                + order*z).exp()
    tol = arb((1,-185))
    I = 2*acb.integral(callback, 0, 64, abs_tol=tol, rel_tol=tol).real + arb(0, arb((1,-550)))
    k = M-order
    return (arb(k+1).lgamma()+w+G/2-k*w.log() + (I/(2*arb.pi()*arb(M).sqrt())).log())


def contour_check(sign):
    n = [(1<<70)+3, (1<<70)+15, (1<<71)+5]
    H = 10+sign
    case = toy(n, [[H*sign]*3 for _ in n], 100*sum(n))
    state = h.setup(case, 140)
    assert len(state.counts) == 1
    z = h.evaluate(state, 140)
    ctx.prec = 320
    logs = [contour(sum(n), arb(H)/10, order) for order in range(3)]
    truth = [lead+logs[sum(n)-sum(k)] for k,lead in targets(case)]
    assert all(y.rad()<arb((1,-175)) and x.overlaps(y) for x,y in zip(z, truth))
    print("large signed contour", sign, "p", state.order, "outputs", len(z),
          "max radius", max(float(x.rad()) for x in z),
          "max midpoint difference", max(float(abs(x.mid()-y.mid())) for x,y in zip(z,truth)))


def weak_check():
    A = [[-6,2,-1],[2,4,1],[-1,1,-5]]
    n = [(1<<70)+3,(1<<71)+71,(1<<79)+5]
    den = 1<<180
    case = toy(n, A, den)
    state = h.setup(case, 140)
    z = h.evaluate(state, 140)
    # Sum the first ten powers of Q directly. Dominate the omitted terms by
    # exp(S)*S^10/10!, S = sum |Aij| Ni Nj / (2 den).
    S = sum(abs(A[i][j])*n[i]*n[j] for i in range(3) for j in range(3))/(2*arb(den))
    err = S.exp()*S**10/3628800
    edges = [(i,j,A[i][j]*(1 if i==j else 2)) for i in range(3) for j in range(i,3)]
    all_powers = [{(0,0,0): 1}]
    for _ in range(9):
        out = {}
        for powers, coeff in all_powers[-1].items():
            for i,j,a in edges:
                x = list(powers)
                x[i] += 1
                x[j] += 1
                out[tuple(x)] = out.get(tuple(x),0)+coeff*a
        all_powers.append(out)
    def falling(k, r):
        return prod(range(k-r+1,k+1))
    truth = []
    for k, lead in targets(case):
        total = arb(0,err)
        scale = 1
        for r, terms in enumerate(all_powers):
            if r:
                scale *= r*2*den
            total += arb(sum(v*prod(falling(x,y) for x,y in zip(k,powers))
                             for powers,v in terms.items()))/scale
        truth.append(lead+total.log())
    assert all(x.overlaps(y) and y.rad()<arb((1,-160)) for x,y in zip(z,truth))
    print("weak full-rank direct expansion", len(z), "outputs, p", state.order, "max radius", max(float(x.rad()) for x in z))


def mixed_check():
    # Strip the two small labels exactly by recurrence. This leaves only
    # univariate derivatives, computed by the independent Cauchy integral.
    M = (1<<82) + 13
    n = [2, 3, M]
    A = [[-6,2,-1], [2,4,1], [-1,1,-5]]
    den = 192*sum(n)
    case = toy(n, A, den)
    state = h.setup(case, 125)
    assert state.order == 2
    z = h.evaluate(state, 125)
    ctx.prec = 320
    H = (1 + (1+arb(4*M*A[2][2])/den).sqrt())/2
    log0 = contour(M, H, 0)
    @lru_cache(None)
    def normalized(k):
        if k[0] == k[1] == 0:
            if k[2] == M:
                return arb(1)
            return (contour(M,H,M-k[2])-log0).exp()
        i = 0 if k[0] else 1
        m = list(k)
        m[i] -= 1
        s = normalized(tuple(m))
        for j, v in enumerate(m):
            if v:
                m[j] -= 1
                s += (v*A[i][j])*normalized(tuple(m))/den
                m[j] += 1
        return s
    truth = [lead+log0+normalized(k).log() for k,lead in targets(case)]
    assert all(x.overlaps(y) and y.rad()<arb((1,-160)) for x,y in zip(z,truth))
    print("mixed full-rank contour", len(z), "outputs, p", state.order, "max radius", max(float(x.rad()) for x in z))


def check():
    local_check([[-6,2,-1],[2,4,1],[-1,1,-5]])
    local_check([[-3,1,-3],[1,4,1],[-3,1,-3]])
    weak_check()
    mixed_check()
    for sign in (-1,1):
        contour_check(sign)
    for scale in (0, -1, 1):
        M = (1<<70)+5
        case = toy([M,M,M], [[scale]*3]*3, 24*M)
        z = h.solve(case, 140)
        if scale == 0:
            assert all(x.overlaps(y) for x,(_,y) in zip(z,targets(case)))
        print("exact row norm", scale, "x 1/8, max radius", max(float(x.rad()) for x in z))


if __name__ == "__main__":
    check()
