"""One exact test of the formal shifted deletion polynomials. No dependencies."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod
from functools import lru_cache

N = (1, 2, 1)
edges = [(2,0,0), (0,3,0), (0,1,1), (1,1,1), (1,2,1), (0,2,2)]
d, n, D, H = len(N), sum(N), max(map(sum, edges)), 3
x = {a: F(prod(z**r for z,r in zip(N,a)), 100*prod(map(factorial,a))*n**(sum(a)-1)) for a in edges}
zero = (0,) * d
one = {(0, zero): F(1)}
def add(P, Q, s=1):
    for a,y in Q.items():
        P[a] = P.get(a, 0) + s*y
def mul(P, Q, p):
    out = {}
    for (l,a), x0 in P.items():
        for (m,b), y in Q.items():
            if l+m+sum(a)+sum(b) > p: continue
            key = (l+m, tuple(i+j for i,j in zip(a,b)))
            out[key] = out.get(key,0) + x0*y
    return out
def shift(P, c):
    out = {}
    for (l,a), x0 in P.items():
        for b in product(*(range(i+1) for i in a)):
            coeff = prod(comb(i,j)*k**(i-j) for i,j,k in zip(a,b,c))
            if coeff:
                key = (l+sum(a)-sum(b), b)
                out[key] = out.get(key,0) + coeff*x0
    return out
def series_mul(P,Q,m,p):
    out = [{} for _ in range(m+1)]
    for t in range(m+1):
        for j in range(t+1):
            add(out[t], mul(P[j],Q[t-j],p))
    return out
def direct(p):
    P = [[one] for _ in N]
    result = []
    for h in range(1,H+1):
        vals = [{} for _ in N]
        marked = {}
        for a in edges:
            for root in range(-1,d):
                if root >= 0 and not a[root]: continue
                b = [int(i==root) for i in range(d)]
                word = [i for i,r in enumerate(a) for _ in range(r-b[i])]
                row = [one]+[{} for _ in range(h-1)] if root < 0 else P[root]
                for j in word:
                    ej = tuple(int(i==j) for i in range(d))
                    factor = {(0,zero): F(1), (0,ej): F(-1,N[j]), (1,zero):F(-b[j],N[j])}
                    child = [mul(factor,shift(poly,b),p) for poly in P[j]]
                    row = series_mul(row,child,h-1,p)
                    b[j] += 1
                if root<0: add(marked,row[h-1],x[a]/h)
                else: add(vals[root],row[h-1],x[a]*a[root]/N[root])
        result.append([marked.get((j,zero),0) for j in range(p+1)])
        for i in range(d): P[i].append(vals[i])
    return result

def exact(k):
    counts = tuple(k*i for i in N)
    weights = {a:-k*x[a]*prod(map(factorial,a))/prod(z**r for z,r in zip(counts,a)) for a in edges}
    @lru_cache(None)
    def partition(v):
        if sum(v)==0: return [F(1)]+[F(0)]*H
        i = next(j for j,t in enumerate(v) if t)
        out = partition(tuple(t-(j==i) for j,t in enumerate(v))).copy()
        for a,w in weights.items():
            if not a[i] or any(y<z for y,z in zip(v,a)): continue
            weight = w*prod(comb(y-(i==j),z-(i==j)) for j,(y,z) in enumerate(zip(v,a)))
            child = partition(tuple(y-z for y,z in zip(v,a)))
            for j in range(H): out[j+1] += weight*child[j]
        return out
    Z = partition(counts)
    L = [0]
    for h in range(1,H+1):
        L.append(Z[h]-sum((j*L[j]*Z[h-j] for j in range(1,h)),F(0))/h)
    return [-a/k for a in L[1:]]
pmax = (D-1)*H+1
full = direct(pmax)
trunc = direct(2)
assert trunc == [row[:3] for row in full]
for h,row in enumerate(full,1):
    assert all(y*(-1)**j >= 0 for j,y in enumerate(row))
    assert not any(row[(D-1)*h+2:])
    for p in range(pmax):
        assert 0 <= (-1)**(p+1)*sum(row[p+1:]) <= abs(row[p+1])
for k in range(1,pmax+2):
    assert exact(k) == [sum(y*F(1,k**j) for j,y in enumerate(row)) for row in full]
print("PASS: N=(1,2,1), D=4, six edges, activity degrees 1..3. Exact matching DP at k=1..11 confirms the complete u-polynomials, all deletion remainders and the p=2 total-degree cutoff.")
