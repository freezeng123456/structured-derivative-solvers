"""Independent coefficient reference for signed quadratic exponentials. See Reference.md."""
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, prod

from flint import arb, ctx, fmpq, fmpz, fmpz_poly


def _groups(case):
    N = tuple(case["N"])
    d = len(N)
    c = tuple(fmpq(*r) for r in case["c"])
    Q = case["matrix"]
    if (not d or len(c) != d or len(Q) != d or any(len(row) != d for row in Q)
            or any(type(n) is not int or n < 2 for n in N) or min(c) <= 0):
        raise ValueError("Invalid orders, means or dimensions")
    A = [tuple(fmpq(*x)/(u*v) for x,v in zip(row,c)) for row,u in zip(Q,c)]
    if A != list(zip(*A)) or max(abs(x) for row in A for x in row)*sum(N)*32 > 1:
        raise ValueError("Expected a symmetric matrix in the small-interaction range")
    by_row = {}
    for i,row in enumerate(A):
        by_row.setdefault(row, []).append(i)
    groups = sorted(by_row.values(), key=lambda g: -sum(N[i] for i in g))
    orders = tuple(sum(N[i] for i in g) for g in groups)
    if len(orders) > 7 or any(n > 4 for n in orders[1:]):
        raise ValueError("Too many small coordinates or several large groups")
    R = tuple(tuple(A[g[0]][h[0]] for h in groups) for g in groups)
    group = [None]*d
    for a,g in enumerate(groups):
        for i in g:
            group[i] = a
    return N, c, orders, R, group


def _small(orders, R):
    """Integer moments of the small block using centered pair counts."""
    m = orders[1:]
    scale = []
    for i in range(1,len(orders)):
        a = R[0][i].q.lcm(R[i][i].q)
        for j,s in enumerate(scale,1):
            a = a.lcm((s*R[i][j]).q)
        scale.append(a)
    cross = [(s*R[0][i]).p for i,s in enumerate(scale,1)]
    strides = [prod(u+1 for u in m[i+1:]) for i in range(len(m))]
    edges = []
    for i,j in combinations_with_replacement(range(len(m)),2):
        w = (scale[i]*scale[j]*R[i+1][j+1]).p
        if w:
            edges.append((i,j,strides[i]+strides[j], w if i == j else 2*w))
    # Count each matching once per distinguished edge at either orientation.
    moments = [fmpz(1)]
    for a in product(*(range(u+1) for u in m)):
        k = sum(a)
        if not k:
            continue
        p = len(moments)
        val = fmpz(0)
        if k % 2 == 0:
            for i,j,step,w in edges:
                mult = a[i]*(a[j] - (i == j))
                if mult:
                    val += mult*w*moments[p-step]
            val //= k
        moments.append(val)
    # Binomial translation back to noncentered moments, one axis at a time.
    for s,u,step in zip(scale,m,strides):
        span = (u+1)*step
        for a in range(u,0,-1):
            weights = [comb(a,k)*s**k for k in range(1,a+1)]
            for offset in range(a*step,len(moments),span):
                for p in range(offset,offset+step):
                    for k,w in enumerate(weights,1):
                        moments[p] += w*moments[p-k*step]

    @lru_cache(None)
    def polynomial(alpha):
        # Select the small vertices paired with the dominant coordinate.
        factors = [[comb(u,k)*w**k for k in range(u+1) if w or not k]
                   for u,w in zip(alpha,cross)]
        coeffs = [fmpz(0)]*(sum(alpha)+1)
        start = sum(a*h for a,h in zip(alpha,strides))
        for k in product(*(range(len(row)) for row in factors)):
            p = start - sum(x*h for x,h in zip(k,strides))
            coeffs[sum(k)] += moments[p]*prod(row[x] for x,row in zip(k,factors))
        return coeffs, prod(s**a for a,s in zip(alpha,scale))
    return polynomial


def _dominant(n, a, accuracy):
    """Log of the n-th derivative of exp(x+a*x*x/2), tails via a continuant."""
    if n < 2 or not a:
        return arb(0)
    # The ratio is <= 1/8. Truncating at h costs <= 2*n*8^(-h-1).
    h = (n.bit_length()+accuracy+2)//3
    p = [fmpz(1)]
    for j in range(1,h+1):
        p.append(p[-1]*(n-2*j+2)*(n-2*j+1)//(2*j))
    den = fmpz_poly(p[::-1])
    num = fmpz_poly([j*p[j] for j in range(h,-1,-1)]).left_shift(h)
    q = num//den
    acc = arb(0)
    x = arb(a)
    for j in range(h,0,-1):
        acc = (acc+arb(q[h-j])/j)*x
    return acc + arb(0,arb((2*n,-3*(h+1))))


def solve(case,b):
    """Return Arb log derivatives for markers (), (i,), (i,j) in row-major order."""
    N,c,orders,R,group = _groups(case)
    polynomial = _small(orders,R)
    d = len(N)
    markers = [()] + [(i,) for i in range(d)] + list(combinations_with_replacement(range(d),2))
    for guard in (76,152,304,608):
        ctx.prec = sum(N).bit_length()+b+guard
        lc = [arb(x).log() for x in c]
        lead = sum(n*x for n,x in zip(N,lc))

        @lru_cache(None)
        def logH(n):
            return _dominant(n, R[0][0], b+guard)

        @lru_cache(None)
        def block(target):
            n = target[0]
            coeffs,den = polynomial(target[1:])
            base = logH(n)
            ratio = arb(coeffs[0])
            fall = fmpz(1)
            for k,w in enumerate(coeffs[1:min(n,len(coeffs)-1)+1],1):
                fall *= n-k+1
                if w:
                    ratio += arb(w*fall)*(logH(n-k)-base).exp()
            if not ratio > 0:
                return arb.nan()
            return base+(ratio/arb(den)).log()

        out = []
        for marker in markers:
            target = list(orders)
            factor = fmpz(1)
            shift = arb(0)
            for t,i in enumerate(marker):
                target[group[i]] -= 1
                factor *= N[i]-marker[:t].count(i)
                shift -= lc[i]
            out.append(lead+shift+arb(factor).log()+block(tuple(target)))
        if all(x.is_finite() and x.rad() < arb((1,-b-25)) for x in out):
            return out
    raise ArithmeticError("Reference radius check failed")
