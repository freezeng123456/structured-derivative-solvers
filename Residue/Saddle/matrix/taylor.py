"""Taylor control. Log series in the only large variable, polynomial Taylor in others."""
from fractions import Fraction as F
from functools import lru_cache
from flint import arb,ctx,arb_poly

def ball(x):
    return arb(x.numerator)/x.denominator

def spine(n,t,length,b):
    # Evaluate log H_m and H_{m-1}/H_m using the Riccati recurrence.
    m=n-length; u=m*t; r=(4*abs(u)).upper()
    if not r<arb(1)/4 or m<2: raise ArithmeticError('scalar row')
    a=(m-1)*t/2
    g=[arb(0),a]; ss=a; gg=a
    tail=(r*r/(1-r)).upper()
    goal=arb((1,-b-16))
    k=2
    while not m*tail<goal:
        z=2*sum(g[i]*g[k-1-i] for i in range(1,k//2))
        if k&1:z+=g[(k-1)//2]**2
        a=(2*k-1-2*m)*t*a+2*u*z
        g.append(a);ss+=a/k;gg+=a
        tail=(tail*r).upper();k+=1
    logbase=m*(ss+arb(0,tail))
    prev=1-2*(gg+arb(0,tail))
    H=[arb(1)]
    for j in range(m,n):
        v=1+j*t*prev
        H.append(H[-1]*v);prev=1/v
    logbase+=H[-1].log()
    S=[arb(1)]
    factor=arb(1)
    for j in range(1,length+1):
        factor*=1-arb(j-1)/n
        S.append(factor*H[-1-j]/H[-1])
    return logbase,S

def setup(case,b):
    N=case['N'];d=len(N)
    ctx.prec=sum(N).bit_length()+b+52+2*d.bit_length()
    c=[F(*x) for x in case['c']]
    rows=[tuple(F(*x)/(a*z) for x,z in zip(row,c)) for row,a in zip(case['matrix'],c)]
    pivot=rows[max(range(d),key=N.__getitem__)]
    ids={pivot:0}
    groups=[ids.setdefault(row,len(ids)) for row in rows]
    reps=[groups.index(j) for j in range(len(ids))]
    counts=[0]*len(reps)
    for h,g in zip(N,groups):counts[g]+=h
    n=counts[0];m=tuple(counts[1:])
    if sum(m)>30:raise ValueError('outside mixed Taylor protocol')
    Q=[[ball(row[j]) for j in reps] for row in ids]
    logb,S=spine(n,Q[0][0],sum(m)+2,b)
    lead=logb+sum(k*ball(x).log() for k,x in zip(N,c))
    shifts=[ball(k/x).log() for k,x in zip(N,c)]
    # S_{l+a}/((n)_a/n^a) for removing a dominant derivatives first.
    kernels=[S,S[1:],[v*n/(n-1) for v in S[2:]]]
    return N,groups,m,Q,lead,shifts,kernels,n

def evaluate(state,b):
    N,group,m,Q,lead,shifts,kernels,n=state
    d=len(N);k=len(m)
    fac=[arb_poly([arb(1),n*row[0]]) for row in Q[1:]]
    def sub(a,i):
        return a[:i]+(a[i]-1,)+a[i+1:]
    @lru_cache(None)
    def poly(a):
        if not any(a):return arb_poly([arb(1)])
        i=next(i for i,v in enumerate(a) if v)
        y=sub(a,i)
        p=fac[i]*poly(y)
        for j,v in enumerate(y):
            if v:p+=poly(sub(y,j))*(v*Q[i+1][j+1])
        return p
    @lru_cache(None)
    def coeff(h):
        a=m
        for i in h:
            if i:a=sub(a,i-1)
        kernel=kernels[h.count(0)]
        return lead+sum(x*y for x,y in zip(poly(a).coeffs(),kernel)).log()
    out=[coeff(())]+[coeff((g,))+s for g,s in zip(group,shifts)]
    for i,g in enumerate(group):
        for j in range(i,d):
            v=coeff(tuple(sorted((g,group[j]))))+shifts[i]+shifts[j]
            if i==j:v+=(-arb(1)/N[i]).log1p()
            out.append(v)
    poly.cache_clear();coeff.cache_clear()
    if not all(x.is_finite() and x.rad()<arb((1,-b-3)) for x in out):
        raise ArithmeticError('precision')
    return out

def solve(case,b):
    return evaluate(setup(case,b),b)
