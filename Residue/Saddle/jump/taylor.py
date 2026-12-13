"""Log-coefficient Taylor control, including rare counts to first order."""
from flint import arb,ctx
from functools import lru_cache

def solve(case,b,extra=0):
    N=case['N']; d=len(N); E=min(N).bit_length()-1; M=1<<E
    ctx.prec=E+b+68+extra
    C,Q,W=([arb(n)/r for n,r in case[key]] for key in ['c','q','w'])
    A=[tuple(a) for a in case['a']]
    markers=[(0,)*d]+[tuple(l*(i==j) for i in range(d)) for l in (1,2) for j in range(d)]+A
    # Each polynomial has its zeros outside |v| <= 1/(8n). Here 8n|v|<1/3.
    # Choose K from an upper dyadic power, no logarithmic roundoff.
    nu=[Q[i]/C[i]**2 for i in range(d)]
    scale=[c.log() for c in C]
    @lru_cache(None)
    def base(i,n):
        # log [z^n]exp(c z + q z^2).
        v=nu[i];nv=n*v;ratio=8*abs(nv)
        assert ratio<arb(1)/3
        # A high precision Arb series: g = (v d/dv log Z_n)/n.
        # g_1=(n-1)v, g_j=(4j-2-4n)v g_(j-1) + 4nv sum g_i g_(j-1-i).
        t=(n-1)*v
        g=[arb(0),t];ss=t
        tolerance=arb(2)**(-b-20-extra)
        tail=n*ratio**2/(1-ratio)
        j=2
        while not tail<tolerance:
            half=sum(g[i]*g[j-1-i] for i in range(1,j//2))
            prod=half*2+(g[(j-1)//2]**2 if j&1 else 0)
            term=((4*j-2-4*n)*v)*g[-1]+4*nv*prod
            g.append(term);ss+=term/j
            tail*=ratio;j+=1
        return n*(ss+scale[i])-arb(n+1).lgamma()+arb(0,tail.upper())
    logs=[]
    fac=sum(arb(n+1).lgamma() for n in N)
    for marker in markers:
        target=[n-a for n,a in zip(N,marker)]
        L=sum(base(i,n) for i,n in enumerate(target))
        S=arb(1)
        for a,w in zip(A,W):
            S+=w*sum((base(i,n-a[i])-base(i,n) for i,n in enumerate(target) if a[i]),start=arb(0)).exp()
        S+=arb(0,arb(1)/(256*M*M))
        logs.append(fac+L+S.log())
    return logs
