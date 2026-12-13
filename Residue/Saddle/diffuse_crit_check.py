"""Internal check for DiffuseCrit.md, standard library only."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, prod
from diffuse_local_check import verify

getcontext().prec = 65

def constants(s):
    q, z = 1+s, 1-s
    a = s/q**2
    f = [q,q**3/z**2,q**5*(3+2*s)/z**5,5*q**7*(3+7*s+2*s**2)/z**8]
    h = [q*q]
    for j in range(1,4):
        h.append((f[j]-h[-1])/a)
    return q, z, a, f, h

def flat(n):
    s = D('0.5')
    q, z, a, f, h = constants(s)
    b = a/n
    x, y = D(1), D(1)
    for m in range(2,n+1):
        w, x, y = x, y, y-b*(m-1)*x
    S = n*(s/2-q.ln())
    L1 = -z.ln()/2
    L2 = n*b**2*q**4*(9+s)/(12*z**3)
    L3 = 5*n*b**3*q**7/(2*z**6)
    def trunc(c):
        return c[0]-b*c[1]+b*b*c[2]
    u = D(2)/n  # repeated marker within class N_i=n/2
    ratio = ((y.ln()-S-L1+L2)/L3, (trunc(f)-x/y)/(b**3*f[3]),
             (trunc(h)-w/y)/(b**3*h[3]),
             ((1-u)*trunc(h)+u*b*b*h[2]-(1-u)*w/y)/
             ((1-u)*b**3*h[3]+u*b*b*h[2]))
    assert all(0 < t <= 1 for t in ratio)
    print("flat", n, *(f"{t:.8f}" for t in ratio))

def indices(e):
    return product(*(range(k+1) for k in e))

def binom(e,g):
    return prod(comb(k,l) for k,l in zip(e,g))

def evaluate(poly,h):
    return sum(binom(h,a)*x for a,x in poly.items())

def shift(h,i):
    return tuple(x+int(i==j) for j,x in enumerate(h))

def graph(N,G):
    I = range(len(N))
    r = [1+sum(g,F())/n for n,g in zip(N,G)]
    A = [[G[i][j]/(N[i]*N[j]*r[i]*r[j]) for j in I] for i in I]
    C = [[A[i][j]*N[j] for j in I] for i in I]
    M = [[r[i]**2*C[i][j] for j in I] for i in I]
    assert max(map(sum,C)) < F(1,4)
    inv = [[(i==j)-M[i][j] for j in I] + [F(i==j) for j in I] for i in I]
    for k in I:
        inv[k] = [x/inv[k][k] for x in inv[k]]
        for i in I:
            if i!=k:
                inv[i] = [x-y*inv[i][k] for x,y in zip(inv[i],inv[k])]
    inv = [x[len(N):] for x in inv]
    def solve(anchor=None):
        d = len(N) if anchor is None else 1
        zero = (0,)*d
        P = [[{zero:x} for x in r]]
        def ev(i,h,l):
            return evaluate(P[l][i],h)
        @lru_cache(None)
        def U(i,h,l):
            g = shift(h,i if anchor is None else 0)
            unmarked = sum(C[i][j]*ev(j,g,l) for j in I) if l<len(P) else 0
            if anchor is None:
                return unmarked + sum(A[i][j]*g[j]*ev(j,g,l-1) for j in I)
            marked = sum(A[i][j]*ev(j,g,l-1) for j in (i,anchor))
            unknown = sum(comb(g[0],k)*max(A[i][j]*P[l-1][j][k,] for j in I)
                          for k in range(l))
            return unmarked + marked + h[0]*unknown
        for l in range(1,4):
            @lru_cache(None)
            def rhs(i,h):
                return r[i]**2*U(i,h,l)+r[i]*sum(ev(i,h,l-j)*U(i,h,j) for j in range(1,l))
            Z = [{} for i in I]
            for degree in range(l,-1,-1):
                for e in indices((degree,)*d):
                    if sum(e)!=degree: continue
                    b = []
                    for i in I:
                        g = shift(e,i if anchor is None else 0)
                        b.append(sum((-1)**(degree-sum(h))*binom(e,h)*rhs(i,h) for h in indices(e))
                                 + sum(M[i][j]*Z[j].get(g,0) for j in I))
                    for i in I:
                        Z[i][e] = sum(inv[i][j]*b[j] for j in I)
                        assert Z[i][e]>=0
            P.append(Z)
            U.cache_clear()
        return lambda i,h: [ev(i,h,l) for l in range(4)]
    E = solve()
    B = [solve(i) for i in I]
    z = (0,)*len(N)
    @lru_cache(None)
    def physical(i,h):
        g = shift(h,i)
        return F(1)/(1-sum(A[i][j]*(N[j]-g[j])*physical(j,g) for j in I if g[j]<N[j]))
    def root(i):
        a = [r[i]]
        for p in range(1,4):
            a.append(r[i]*sum(a[p-k]*(sum(C[i][j]*B[i](j,(0,))[k] for j in I)
                                        +A[i][i]*B[i](i,(0,))[k-1]) for k in range(1,p+1)))
        return a
    def mul(x,y):
        return [sum(x[j]*y[p-j] for j in range(p+1)) for p in range(4)]
    def trunc(x):
        return x[0]-x[1]+x[2]
    count=0
    actual=[]
    gr=verify(N,r,A,inv)
    over=[]
    for i in I:
        e, b = E(i,z),root(i)
        assert 0<=trunc(e)-physical(i,z)<=e[3]<=b[3]
        for p in (1,2,3):
            assert e[p]==sum(A[i][j]*N[j]*gr[i][j][0][p-1] for j in I)
        for j in I:
            h = shift(z,i)
            t, w = mul(e,E(j,h)),mul(b,B[i](j,(0,)))
            assert t==mul(E(j,z),E(i,shift(z,j)))
            assert all(x<=y for x,y in zip(t,w))
            d = F(i==j,N[i])
            assert gr[i][j][0]==[t[p]+d*t[p-1] for p in (1,2,3)]
            assert gr[i][j][2]==d*t[2]
            over.append(float(gr[i][j][1]/t[3]))
            exact = (1-d)*physical(i,z)*physical(j,h) if d<1 else F(0)
            rem = (1-d)*trunc(t)+d*t[2]-exact
            assert 0<=rem<=(1-d)*t[3]+d*t[2]<=(1-d)*w[3]+d*w[2]
            actual.append(float(t[3]/w[3]))
            count+=1
    print("diagram gradients matched, largest relative K4 excess on bare pair coefficient", f"{max(over):.7g}")
    print("rational", N, count, "pair checks, min/max exact H3 over anchored H3",
          f"{min(actual):.6f}", f"{max(actual):.6f}")

print("n, signed remainder over claimed bound for log, singleton, distinct, repeated")
for n in (2, 20, 200, 2000, 20000, 200000):
    flat(n)
for N,G,t in [
    ((1,4,3), ((0,2,1),(2,3,1),(1,1,0)),14),
    ((3,2,4), ((0,1,0),(1,0,3),(0,3,0)),10),
    ((2,1,1), ((1,1,1),(1,1,1),(1,1,1)),20),
    ((1,2,3,1), ((1,1,0,2),(1,0,3,1),(0,3,0,1),(2,1,1,0)),18),
    ((1,2,4), ((1,2,4),(2,4,8),(4,8,16)),40),
]:
    graph(N, [[F(c,t) for c in row] for row in G])
