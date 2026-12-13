"""Exact check of the scaled cavity shifts against independent factorial coefficients."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

N = (1, 2)
types = ((2, 0), (1, 1), (0, 3), (2, 2))
K = 3
P = 4
zero = (0,) * len(types)
indices = sorted((k for k in product(range(K+1), repeat=len(types))
                  if 0 < sum(k) <= K), key=sum)
colors = range(len(N))
slots = range(len(types))
maxdeg = K * max(map(sum, types))
bernoulli = [1, Q(1,2), Q(1,6), 0, Q(-1,30)]

def sub(a, b):
    return tuple(i-j for i,j in zip(a,b))

def shift(v, i, diff=1):
    return tuple(x + (diff if j == i else 0) for j,x in enumerate(v))

def splits(k):
    for u in product(*(range(ki+1) for ki in k)):
        yield u, sub(k, u)

def add(a,b):
    return tuple((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                 for i in range(max(len(a), len(b))))

def scale(a,c):
    return tuple(v*c for v in a)

def mul(a,b,limit=maxdeg):
    if not a or not b:
        return ()
    out = [0] * min(limit+1, len(a)+len(b)-1)
    for i,ai in enumerate(a):
        if ai:
            for j,bj in enumerate(b[:len(out)-i]):
                out[i+j] += ai*bj
    return tuple(out)

def coeff(a,i):
    return a[i] if 0 <= i < len(a) else 0

def log_series(f,limit=maxdeg):
    assert f[zero] == (1,)
    logs = {}
    for k in indices:
        out = f[k]
        for u,v in splits(k):
            if u != zero and v != zero:
                out = add(out, scale(mul(logs[u], f[v],limit), Q(-sum(u),sum(k))))
        logs[k] = out
    return logs

def independent():
    # Z with activity y_a z substituted in the scaled problem,
    # suppressing the Laurent pole by a shift of the exponent.
    Z = {zero:(1,)}
    for k in indices:
        term = (Q((-1)**sum(k), prod(map(factorial,k))),)
        for i in colors:
            hits = sum(types[a][i] * k[a] for a in slots)
            for j in range(hits):
                term = mul(term, (N[i],-j))
        Z[k] = term
    return log_series(Z)

def cavity(weights, i):
    # x_a = weights^a y_a. Incorporate N_j - z*h_j into the list product.
    @lru_cache(None)
    def T(h, a, k):
        if not any(a):
            return (1,) if k == zero else ()
        j = next(j for j in colors if a[j])
        acc = ()
        for u,v in splits(k):
            acc = add(acc, mul(ratio(h,j,u), T(shift(h,j),shift(a,j,-1),v), P))
        return mul((weights[j], -h[j]), acc, P)

    @lru_cache(None)
    def ratio(h, j, k):
        if k == zero:
            return (1,)
        acc = ()
        for a in slots:
            if k[a] and types[a][j]:
                for u,v in splits(shift(k,a,-1)):
                    term = mul(T(shift(h,j),shift(types[a],j,-1),u),ratio(h,j,v),P)
                    acc = add(acc,scale(term,types[a][j]))
        return acc

    h = (0,) * len(weights)
    f = {k:ratio(h,i,k) for k in [zero]+indices}
    marked = {}
    if tuple(weights) == N:
        for k in indices:
            for a in slots:
                if k[a]:
                    marked[k,a] = T(h,types[a],shift(k,a,-1))
    return log_series(f,P), marked

def lagrange(j):
    a = (1,)
    for m in range(maxdeg+1):
        if j != m:
            a = scale(mul(a, (-m,1),P), Q(1,j-m))
    return a

if __name__ == '__main__':
    logs = independent()
    basis = [lagrange(j) for j in range(maxdeg+1)]
    local = {}
    for i in colors:
        local[i] = []
        for j in range(maxdeg+1):
            f, marked = cavity(shift(N,i,j),i)
            local[i].append(f)
            if not j:
                T = marked
    checked = 0
    for k in indices:
        n = sum(k)
        assert all(v == 0 for v in logs[k][:n-1])
        A = lambda p: coeff(logs[k], n-1+p)
        delta = sum(logs[k][n:])
        for p in range(P+1):
            shifted = 0
            for i in colors:
                for j in range(maxdeg+1):
                    for ell in range(p+1):
                        shifted -= N[i] * bernoulli[ell] * coeff(basis[j],ell) * coeff(local[i][j][k],p-ell)
            for a in slots:
                if k[a]:
                    marked = coeff(T[k,a],p)
                    assert -marked == k[a]*A(p), (k,p,a,marked,A(p))
                    shifted += (sum(types[a])-1)*marked
            assert shifted == (1-p)*A(p), (k,p,shifted,A(p))
            if p:
                assert (-1)**(p-1)*A(p) >= 0
                error = (-1)**p * (delta - sum(A(j) for j in range(1,p+1)))
                assert 0 <= error <= (-1)**p * A(p+1)
            checked += 1
    print(f'PASS {len(indices)} multi-indices x {P+1} orders = {checked} Euler, marking and sign checks')
    print(f'N={N}, hyperedges={types}, strict rational arithmetic, total edge degree <= {K}')
