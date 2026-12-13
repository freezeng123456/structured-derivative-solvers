"""Exact check of positive graph formula (H), independent of tree inequalities.

Choose lambda_b=t*w_b, making r linear and the input x_b=t*w_b/r^b.
Compare high-degree Wick contractions with the original factorial series.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod, comb, factorial
from collections import defaultdict

N=(1,3)
weights={(1,1):2, (0,2):1, (2,1):3, (1,3):2}
E=list(weights)
d=len(N)
I=range(d)
H=6
pmax=3
zero=(0,)*(2*d)
one=(Q(1),)

def add(f,g):
    return tuple((f[i] if i<len(f) else 0)+(g[i] if i<len(g) else 0)
                 for i in range(max(len(f),len(g))))
def times(f,c):
    return tuple(c*a for a in f)
def mul(f,g,limit=H):
    if not f or not g: return ()
    result=[0]*min(limit+1,len(f)+len(g)-1)
    for i,a in enumerate(f):
        if not a: continue
        for j,b in enumerate(g[:len(result)-i]):
            if b: result[i+j]+=a*b
    return tuple(result)
def value(f,j):
    return f[j] if j<len(f) else 0
def change(a,i,k):
    return a[:i]+(a[i]+k,)+a[i+1:]
def choose(u,v):
    return prod(comb(a,b) for a,b in zip(u,v))
def subvectors(n):
    for k in product(range(n+1),repeat=d):
        if sum(k)==n: yield k
def factorial_series():
    # Direct coefficients of [x^nu] z^|nu| log Z_(N/z)(x/z).
    D=max(map(sum,E))
    z={}
    logs={}
    output=[[Q(0)]*(H+1) for _ in range(pmax+1)]
    slope=[sum(Q(weights[a]*a[i],N[i]) for a in E) for i in I]
    for nu in sorted((k for k in product(range(H+1),repeat=len(E)) if 0<sum(k)<=H),key=sum):
        n=sum(nu)
        hits=[sum(u*b[i] for u,b in zip(nu,E)) for i in I]
        coeff=(Q((-1)**n,prod(map(factorial,nu))),)
        for i,h in enumerate(hits):
            for j in range(h):
                coeff=mul(coeff,(1,-Q(j,N[i])),H*D)
        z[nu]=coeff
        for k in product(*(range(a+1) for a in nu)):
            if k==nu or not any(k): continue
            l=tuple(a-b for a,b in zip(nu,k))
            coeff=add(coeff,times(mul(logs[k],z[l],H*D),-Q(sum(k),n)))
        logs[nu]=coeff
        # Substitute x_b=t*w_b/r^b, with r_i=1+t*slope_i.
        radial=(Q(prod(weights[a]**m for a,m in zip(E,nu))),)
        for i,h in enumerate(hits):
            if h:
                radial=mul(radial,tuple(comb(h+j-1,j)*(-slope[i])**j for j in range(H-n+1)))
        for p in range(pmax+1):
            correction=(-1)**p*value(coeff,n+p)
            for j in range(H-n+1):
                output[p][j+n]+=value(radial,j)*correction
    return output

def graph_formula():
    # M=(I-tB)^(-1) diag(1/N)
    def mat(f):
        return [[f(i,j) for j in I] for i in I]
    B=mat(lambda i,j:sum(Q(w*a[i]*(a[j]-(i==j)),N[i]) for a,w in weights.items()))
    powers=[mat(lambda i,j:int(i==j))]
    for h in range(H):
        powers.append(mat(lambda i,j:sum(B[i][l]*powers[-1][l][j] for l in I)))
    def cov(i,j):
        return tuple(Q(value[i%d][j%d],N[j%d]) if h or min(i,j)<d else 0
                     for h,value in enumerate(powers))
    covars=[[cov(i,j) for j in range(2*d)] for i in range(2*d)]
    @lru_cache(None)
    def wick(key):
        if not any(key): return one
        i=next(i for i,v in enumerate(key) if v)
        key=change(key,i,-1)
        ans=()
        for j,m in enumerate(key):
            if m:
                ans=add(ans,times(mul(covars[i][j],wick(change(key,j,-1))),m))
        return ans
    # [v^j] of exponent, represented by (monomial in Y,Z, weight, t-degree).
    expnt={}
    for j in range(1,2*pmax+1):
        h=j+2
        terms=[]
        for hit in subvectors(h):
            c=sum(w*choose(a,hit) for a,w in weights.items())
            if c: terms.append((hit+(0,)*d,c,1))
        terms.extend((change(zero,d+i,h),Q(N[i],h),0) for i in I)
        expnt[j]=terms
    # Exponential recursion and Wick pairing. Keep even moments only.
    exp=[{(zero,0):Q(1)}]
    moments=[one]
    for s in range(1,2*pmax+1):
        coeff=defaultdict(Q)
        for j in range(1,s+1):
            for hit,c,h in expnt[j]:
                for (k,t),a in exp[s-j].items():
                    if h+t<=H:
                        n=tuple(x+y for x,y in zip(hit,k))
                        coeff[n,h+t]+=a*c*Q(j,s)
        exp.append(coeff)
        if s%2: continue
        ans=()
        for (k,t),a in coeff.items():
            ans=add(ans,times((0,)*t+wick(k)[:H+1-t],a))
        moments.append(ans)
    # Log in v^2. The disconnected contractions must cancel.
    out=[[0]+[sum(powers[h][i][i] for i in I)*Q(1,2*h) for h in range(1,H+1)]]
    for p in range(1,pmax+1):
        t=moments[p]
        for j in range(1,p):
            t=add(t,times(mul(out[j],moments[p-j]),-Q(j,p)))
        out.append(t)
    return out

if __name__=='__main__':
    a=factorial_series()
    b=graph_formula()
    for p in range(pmax+1):
        for i in range(H+1):
            assert a[p][i]==value(b[p],i)>=0,(p,i,a[p][i],value(b[p],i))
        print('PASS L%d exact rational through t^%d, highest coefficient %s'%(p+1,H,a[p][H]))
    print(f'N={N}, lambda=t*{weights}')
