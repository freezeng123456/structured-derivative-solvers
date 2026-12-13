"""Finite exact checks of LocalCrit.md. Uses only the standard library."""
from fractions import Fraction as Q
from math import prod, factorial, comb
from itertools import product, permutations
import sys

N = (1, 2, 7)
edges = ((2,0,0), (1,1,0), (0,1,1), (1,0,2), (1,0,0), (0,2,1))
if '--quartic' in sys.argv:
    edges=edges[:-1]+((0,2,2),)
K, J = 4, 3
d = len(N)
I, A = range(d), range(len(edges))
D = max(map(sum, edges))
zero = (0,)*len(A)
unit = lambda i,n: tuple(int(j==i) for j in range(n))
indices = sorted((u for u in product(range(K+1), repeat=len(A))
                  if 0 < sum(u) <= K),key=sum)

def add(a,b):
    return tuple(i+j for i,j in zip(a,b))
def sub(a,b):
    return tuple(i-j for i,j in zip(a,b))
def falling(a):
    return tuple(i for i,j in enumerate(a) for _ in range(j))

# Compute [x^u] z^|u| log Z_(N/z)(x/z) directly as a polynomial in z.
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return c
Z, logs = {}, {}
for u in indices:
    h=sum(u)
    f=[Q((-1)**h,prod(map(factorial,u)))]
    for i in I:
        for j in range(sum(edges[a][i]*u[a] for a in A)):
            f=mul(f,[1,-Q(j,N[i])])
    Z[u]=f
    t=f.copy()
    for v in product(*(range(a+1) for a in u)):
        if v==u or v==zero: continue
        r=Q(sum(v),h)
        for j,c in enumerate(mul(logs[v],Z[sub(u,v)])):
            t[j]-=r*c
    logs[u]=t
    assert not any(t[:h-1])
def exact(u,p):
    j=sum(u)+p
    return (-1)**p*logs[u][j] if j<len(logs[u]) else 0

# Truncated multivariate arithmetic for independent resolvents and contractions.
class Poly(dict):
    def __add__(self,y):
        if not isinstance(y,Poly): y=const(y)
        f=Poly(self)
        for u,b in y.items():
            f[u]=f.get(u,0)+b
            if not f[u]: del f[u]
        return f
    __radd__=__add__
    def __neg__(self):
        return self*(-1)
    def __sub__(self,y):
        return self+(-y)
    def __mul__(self,y):
        if not isinstance(y,Poly): return Poly({u:b*y for u,b in self.items() if b*y})
        f=Poly()
        for u,b in self.items():
            h=K-sum(u)
            for v,c in y.items():
                if sum(v)<=h:
                    w=add(u,v)
                    f[w]=f.get(w,0)+b*c
        return f
    __rmul__=__mul__
    def __pow__(self,j):
        return prod([self]*j,start=const(1))
    def diff(self,a):
        return Poly({sub(u,unit(a,len(A))):u[a]*b for u,b in self.items() if u[a]})
    def small(self):
        return {u:c for u,c in self.items() if sum(u)<K and c}

def const(x):
    return Poly({zero:x}) if x else Poly()
def mat(f):
    return [[f(i,j) for j in I] for i in I]
def mx(U,V):
    return mat(lambda i,j:sum(U[i][k]*V[k][j] for k in I))
def inner(v,w):
    return sum(a*b for a,b in zip(v,w))
def mv(U,v):
    return [inner(row,v) for row in U]
X=[Poly({unit(a,len(A)):1}) for a in A]
r=[const(1) for _ in I]
def R(a):
    return prod(r[i] for i in falling(edges[a]))
for _ in range(K):
    z=[X[a]*R(a) for a in A]
    r=[1+sum(Q(edges[a][i],N[i])*z[a] for a in A) for i in I]
ratios=[R(a) for a in A]
z=[X[a]*ratios[a] for a in A]
c=[[Q(edges[a][i],N[i])*z[a] for a in A] for i in I]
B=mat(lambda i,j:sum((edges[a][j]-(i==j))*c[i][a] for a in A))
P=mat(lambda i,j:const(int(i==j)))
for _ in range(K):
    T=mx(B,P)
    P=mat(lambda i,j:T[i][j]+int(i==j))
M=mat(lambda i,j:P[i][j]*Q(1,N[j]))
assert all(M[i][j]==M[j][i] for i in I for j in I)
for p in range(J+1):
    W=mat(lambda i,j:M[i][j]*Q(1,N[i]**p))
    U=mx(P,W)
    F=sum(Q(1,2*N[i]**p)*(P[i][i]-1) for i in I)
    G=Poly({u:exact(u,p) for u in indices if exact(u,p)})
    def bound(h):
        return Q(comb(1+(D-1)*h,2)**p,factorial(p+1))
    def sharper(u):
        t=sum(v*(sum(b)-1) for v,b in zip(u,edges))
        a=Q((t+1)**p*prod(t-j for j in range(1,p+1)), 2**p*factorial(p+1))
        if p==2 and t>=1:
            assert a==comb(t-1,4)+Q(9,4)*comb(t-1,3)+Q(4,3)*comb(t-1,2)
        return a
    for u in indices:
        assert 0 <= exact(u,p) <= sharper(u)*F.get(u,0) <= bound(sum(u))*F.get(u,0)
    for reverse in (False,True):
        def positions(a,i=None):
            s=sorted(falling(edges[a]),reverse=reverse)
            if i is not None:
                s.remove(i)
                s=[i]+s
            return s
        def pair(H,s):
            return sum(H[j][i] for t,i in enumerate(s) for j in s[:t])
        def form(H):
            g=[sum(c[i][a]*pair(H,positions(a,i)) for a in A if edges[a][i]) for i in I]
            Pg=mv(P,g)
            return [ratios[a]*(pair(H,positions(a))+inner(edges[a],Pg)) for a in A]
        L,V=form(W),form(U)
        for a in A:
            assert V[a].small()==F.diff(a).small()
            derivative=G.diff(a)
            for u in [zero]+[v for v in indices if sum(v)<K]:
                assert 0<=derivative.get(u,0)<=sharper(add(u,unit(a,len(A))))*L[a].get(u,0)<=bound(sum(u)+1)*L[a].get(u,0)
                assert 0<=L[a].get(u,0)<=V[a].get(u,0)
        diff=G.diff(4)-sum(Q(edges[a][0],N[0])*X[a]*G.diff(a) for a in A if a!=4)
        assert not any(t for u,t in diff.small().items() if not u[4])

# Explicit L2, preserving the indexed singleton and interaction terms separately.
vecs=[unit(i,d) for i in I]+list(edges)
weights=[N[i]*r[i] for i in I]+[-v for v in z]
idx=range(len(vecs))
gram=[[inner(b,mv(M,a)) for a in vecs] for b in vecs]
t=[sum(weights[j]*gram[j][j]*vecs[j][i] for j in idx) for i in I]
answer=Q(1,8)*inner(t,mv(M,t))+Q(1,12)*sum(
    weights[i]*weights[j]*gram[i][j]**3 for i in idx for j in idx)
answer-=Q(1,8)*sum(weights[i]*gram[i][i]**2 for i in idx)
answer-=sum(Q(1,12*n) for n in N)
assert not answer.get(zero,0)
for u in indices:
    assert answer.get(u,0)==exact(u,1)
# Nonnegative representation by falling tensors, including repeated colors.
def fall_tensor(order):
    C={}
    for a in A:
        for u in permutations(falling(edges[a]),order):
            C[u]=C.get(u,0)+z[a]
    return C
C,F4=fall_tensor(3),fall_tensor(4)
h=[sum(B[i][j]*P[j][i] for j in I) for i in I]
g=[sum(w*M[j][k] for (l,j,k),w in C.items() if l==i) for i in I]
root=[2*h[i]+g[i] for i in I]
positive=Q(1,8)*inner(root,mv(M,root))
positive+=sum(Q(1,12*N[i])*(3*h[i]**2+4*h[i]**3) for i in I)
positive+=sum(Q(N[i]*N[j],3)*M[i][j]**3 for i in I for j in I if i!=j)
positive+=sum(Q(N[i],3)*w*M[i][j]*M[i][k]*M[i][l] for i in I for (j,k,l),w in C.items())
positive+=Q(1,12)*sum(w*v*M[i][l]*M[j][m]*M[k][n] for (i,j,k),w in C.items() for (l,m,n),v in C.items())
positive+=Q(1,8)*sum(w*M[i][j]*M[k][l] for (i,j,k,l),w in F4.items())
assert not any((positive-answer).values())
print(f'PASS nonnegative second correction D={D} with {len(C)} cubic and {len(F4)} quartic tensor entries')
print(f'PASS exact rational N={N} max activity degree={K} p=0..{J}')
print(f'{len(indices)} monomials x {J+1} value checks, {len(indices)} L2 checks')
print(f'{len(A)} markers x {comb(len(A)+K-1,K-1)} monomials x {J+1} truncation orders x two list orientations')
print('Linear chain, weighted matrix derivative and weighted degree improvements hold.')

# Direct finite-population test with signed rational activities and all markers.
from functools import lru_cache
x=(Q(-1,128),Q(1,100),Q(-1,75),Q(1,90),0,0)
s,eta,R0=Q(1,2),Q(3,4),2
q=1+s
for i in I:
    costs=[R0*edges[a][i]*abs(x[a])*q**sum(edges[a])/N[i] for a in A]
    assert sum(costs)<=s and sum(v*(sum(edges[a])-1) for a,v in enumerate(costs))<=eta
def falling_fraction(n,k):
    return Q(prod(n-j for j in range(k)),n**k)
@lru_cache(None)
def partition(h):
    y=0
    for u in product(*(range(1+min((N[i]-h[i])//e for i,e in enumerate(b) if e)) for b in edges)):
        hit=tuple(h[i]+sum(u[a]*edges[a][i] for a in A) for i in I)
        y+=prod(Q((-x[a])**u[a],factorial(u[a])) for a in A)*prod(falling_fraction(n,t) for n,t in zip(N,hit))
    return y
base=partition((0,)*d)
count=0
for b in product(range(D+1),repeat=d):
    if not 0<sum(b)<=D: continue
    if any(b[i]>N[i] for i in I):
        assert not partition(b)
    else:
        bound=(q/(q+s))**sum(b)*prod(falling_fraction(n,k) for n,k in zip(N,b))
        assert abs(partition(b)/base)>=bound>0
    count+=1
print(f'PASS actual marker lower bounds or exact zero, {count} markers of degree 1..{D}')
