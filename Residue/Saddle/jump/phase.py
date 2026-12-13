"""Cubic Gaussian characteristic-function sum. Keep every marker as an external phase.
Balanced tilt 1. Signed interactions of arbitrary positive degree. python-flint 0.9.0."""
from flint import arb,arb_mat,ctx
from math import prod
from itertools import combinations_with_replacement
from fractions import Fraction as Q

def setup(case,b):
    N=case['N'];d=len(N); E=max(N).bit_length()
    ctx.prec=3*E+b+80
    a=[tuple(k*int(i==j) for i in range(d)) for k in (1,2) for j in range(d)]
    a.extend(tuple(row) for row in case['a'])
    lam=[Q(n,r) for key in ['c','q','w'] for n,r in case[key]]
    m=len(a); assert m==len(lam)
    norm=[sum(u) for u in a]
    delta=min([Q(1)]+[(lam[i]-sum(-w*l*u[i] for u,w,l in zip(a,lam,norm) if w<0))/N[i] for i in range(d)])
    assert delta>0
    K=max([Q(1)]+[sum(abs(w)*l**3*u[i] for u,w,l in zip(a,lam,norm))/N[i] for i in range(d)])
    tau=K**2/delta**3*sum(Q(1,n) for n in N)
    assert tau*2<=Q(1,10000)
    assert all(sum(w*u[i] for w,u in zip(lam,a))==n for i,n in enumerate(N))
    err=(5000*tau)**2
    ball=arb(0,(arb(err.numerator)/err.denominator).upper())
    w=[arb(v.numerator)/v.denominator for v in lam]
    B=arb_mat([[sum(t*u[i]*u[j] for t,u in zip(w,a)) for j in range(d)] for i in range(d)])
    basis=arb_mat([list(u) for u in a]+[[0]*d,N])
    gram=(basis*B.inv()*basis.transpose()).tolist()
    L=sum(w); G=gram
    pref=sum(arb(y+1).lgamma() for y in N)+L-(B.det().log()+d*(2*arb.pi()).log())/2
    # q_mu is used at every order of the exponential series.
    qmu=G[m+1][m+1]/2
    ds=[G[j][j]/2 for j in range(m+1)]
    lins=[G[j][m+1] for j in range(m+1)]
    f=arb(d)/2-L
    rows=[[] for _ in range(4)]
    for l in range(4):
        for ids in combinations_with_replacement(range(m),l):
            v=prod((w[j] for j in ids),start=arb(1))
            if l>=2 and ids[0]==ids[1]:v/=2
            if l==3 and ids[1]==ids[2]:v/=3 if ids[0]==ids[1] else 2
            constant=sum((ds[j] for j in ids),start=arb(0))
            constant+=sum(G[j][i] for ix,i in enumerate(ids) for j in ids[:ix])
            linear=sum(lins[j] for j in ids) if l<3 else None
            rows[l].append((ids,v,constant,linear))
    return d,m,pref,ball,G,ds,lins,f,qmu,rows

def evaluate(state):
    d,m,pref,ball,G,ds,lins,f,qmu,rows=state
    result=[]
    for mark in [m]+list(range(m)):
        out=arb(0); shift=G[mark]; h=ds[mark]
        for l in range(4):
            for ids,w,const,lin in rows[l]:
                v=const+h
                for j in ids:v+=shift[j]
                prob=w*(-v).exp()
                if l==3:
                    out+=prob;continue
                x=lin+lins[mark]-v
                one=f+x
                poly=1+one
                if l<2:
                    two=x-qmu+arb(d)/4
                    poly+=two+one*one/2
                    if not l:poly+=x-qmu+arb(d)/6+one*two+one**3/6
                out+=prob*poly
        z=out+ball
        if not z>0:raise ArithmeticError("nonpositive normalized output")
        result.append(pref+z.log())
    return result
def solve(case,b):
    return evaluate(setup(case,b))
