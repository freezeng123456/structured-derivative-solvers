"""Direct exact coefficients of z P'(z)/P(z) followed by interval evaluation."""
from flint import arb,ctx,fmpz,fmpz_poly
from functools import lru_cache

def solve(case,b):
    N=case['N']; d=len(N); E=min(N).bit_length()-1; M=1<<E
    ctx.prec=E+b+108
    C,Q,W=([arb(n)/r for n,r in case[key]] for key in ['c','q','w'])
    A=[tuple(a) for a in case['a']]
    markers=[(0,)*d]+[tuple(l*(i==j) for i in range(d)) for l in (1,2) for j in range(d)]+A
    @lru_cache(None)
    def base(i,n):
        v=Q[i]/C[i]**2
        r=8*n*abs(v)
        assert r<arb(1)/3
        tail=n*r
        p=[fmpz(1)]
        while tail>arb(2)**(-b-42):
            j=len(p)
            p.append(p[-1]*(n-2*j+2)*(n-2*j+1)//j)
            tail*=r
        # P(0)=1. Reversed Euclidean division gives coefficients 0..h of vP'/P.
        h=len(p)-1
        den=fmpz_poly(p[::-1])
        num=fmpz_poly([i*p[i] for i in range(h,-1,-1)]).left_shift(h)
        vals=num//den
        lhs=arb(0)
        for j in range(h,0,-1):
            lhs=(lhs+arb(vals[h-j])/j)*v
        return lhs+arb(0,(2*tail).upper())+n*C[i].log()-arb(n+1).lgamma()
    out=[]
    fac=sum(arb(n+1).lgamma() for n in N)
    for marker in markers:
        target=[n-a for n,a in zip(N,marker)]
        L=sum(base(i,n) for i,n in enumerate(target))
        corr=arb(1)
        for a,w in zip(A,W):
            corr+=w*(sum(base(i,n-a[i]) for i,n in enumerate(target))-L).exp()
        corr+=arb(0,arb(1)/(256*M*M))
        out.append(fac+L+corr.log())
    return out
