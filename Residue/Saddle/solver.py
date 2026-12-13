"""Ball implementation of the large-multiplicity expansion. python-flint 0.9.0.
Input f=exp(sum z_i + sum w_a z^a), w_a=(real+imag*i)/den.
Output natural logs on the branch continued from vanishing interactions.
The three fixed safety constants are R=2, s=1, eta=3/4.
"""
from flint import arb,acb,acb_mat,ctx
from math import factorial,prod
from functools import lru_cache
import time,json

def ball(e):
    v=arb(0,arb(e).upper())
    return acb(v,v)
def mon(z,a):
    return prod((v**p for v,p in zip(z,a) if p),start=acb(1))
def unit(i,d):
    return tuple(int(j==i) for j in range(d))
def sub(a,b):
    return tuple(i-j for i,j in zip(a,b))
def add(a,b):
    return tuple(i+j for i,j in zip(a,b))
def mul(a,b):
    w={}
    for i,x in a.items():
        for j,y in b.items():
            k=add(i,j)
            w[k]=w.get(k,0)+x*y
    return w

def gaussian(N,r,X,C,p):
    """Coefficients [v^2],...,[v^(2p-2)] of log G, evaluated by Wick contraction."""
    if p==1:return []
    d=len(N)
    zero=(0,)*d
    U=[unit(i,d) for i in range(d)]
    @lru_cache(None)
    def moment(a):
        if not any(a):return acb(1)
        i=next(j for j,v in enumerate(a) if v)
        v=sub(a,U[i])
        return sum(n*C[i,j]*moment(sub(v,U[j])) for j,n in enumerate(v) if n)
    order=2*(p-1)
    # Linear forms followed by their powers.
    lines=[(U[i],N[i]*r[i]) for i in range(d)]+[(a,-v) for a,v in X]
    lin=[{U[i]:n for i,n in enumerate(a) if n} for a,v in lines]
    powers=[mul(li,li) for li in lin]
    phi=[{}];exp=[{zero:acb(1)}];g=[acb(1)];logs=[acb(0)]
    for h in range(1,order+1):
        row={}
        for j,(a,coef) in enumerate(lines):
            powers[j]=mul(powers[j],lin[j])
            factor=coef*acb(0,1)**(h+2)/factorial(h+2)
            for e,v in powers[j].items():row[e]=row.get(e,0)+v*factor
        phi.append(row)
        eh={}
        for j in range(1,h+1):
            for e,v in mul(phi[j],exp[h-j]).items():
                eh[e]=eh.get(e,0)+v*j
        eh={e:v/h for e,v in eh.items()};exp.append(eh)
        if h%2==0:
            g.append(sum((v*moment(e) for e,v in eh.items()),start=acb(0)))
            k=h//2
            logs.append(g[k]-sum(j*logs[j]*g[k-j] for j in range(1,k))/k)
    return logs[1:]

def center(N,x):
    d=len(N)
    def step(r):return [1+sum(ai*w*mon(r,a) for a,w in x if (ai:=a[i]))/arb(N[i]) for i in range(d)]
    # Newton supplies only midpoints. The independently evaluated fixed-point
    # defect times 1/(1-7/16) certifies the solution on the radius-two polydisk.
    r=[acb(1)]*d
    for iteration in range(ctx.prec.bit_length()+5):
        f=step(r)
        gap=max(abs(u-v).upper() for u,v in zip(f,r))
        if gap<arb(2)**(-ctx.prec+20):break
        J=acb_mat([[int(i==j)-sum(a[i]*a[j]*w*mon(r,a)/r[j] for a,w in x)/arb(N[i])
                    for j in range(d)] for i in range(d)])
        diff=J.solve(acb_mat([[u-v] for u,v in zip(f,r)]))
        r=[(u+diff[i,0]).mid() for i,u in enumerate(r)]
    if not all(abs(u)<2 for u in r):raise ArithmeticError("midpoint outside contractive box")
    return [u+ball(2*gap) for u in r]

def core(N,slots,b=80,maxorder=4,force=None):
    """N_i >=1. Return log, largest correction index, independent truncation bound."""
    d=len(N)
    if min(N)<1:raise ValueError("expect strictly positive remaining orders")
    x=[(a,-acb(re,im)*prod(n**v for n,v in zip(N,a))/den)
                 for a,re,im,den in slots if all(v<=n for n,v in zip(N,a))]
    if not x:return acb(0),0,arb(0)
    # The second hypothesis with eta=3/4 implies the first since |a|>=2.
    for i,n in enumerate(N):
        lhs=sum((2*(sum(a)-1)*a[i]*(1<<sum(a))*abs(w) for a,w in x),start=arb(0))
        if not lhs*4<3*n:raise ValueError("outside implemented certificate")
    D=max(sum(a) for a,w in x);m=min(N)
    l2=arb(2).log();C=d*l2
    for p in range(1,maxorder+1):
        err=C*(arb(D**2)/m*(2*p/arb(1).exp()/l2)**2)**p/factorial(p+1)
        if p==force or (force is None and err<arb(2)**(-b-6)):break
    else:raise ArithmeticError("large-order bound insufficient, use activity expansion")
    r=center(N,x)
    X=[(a,w*mon(r,a)) for a,w in x]
    S=sum(n*(v-1-v.log()) for n,v in zip(N,r))-sum(v for a,v in X)
    A=acb_mat([[int(i==j)-sum(a[i]*(a[j]-int(i==j))*w for a,w in X)/arb(N[i])
                for j in range(d)] for i in range(d)])
    # Leading principal minor quotients stay in a disk about 1 under strict
    # row dominance, so their principal logs give the continued branch.
    F=acb(0);prev=acb(1)
    for j in range(1,d+1):
        det=acb_mat([[A[u,v] for v in range(j)] for u in range(j)]).det()
        quotient=det/prev
        if not quotient.real>0:raise ArithmeticError("uncertified log branch")
        F-=quotient.log()/2
        prev=det
    if p>1:
        H=acb_mat([[N[i]*A[i,j] for j in range(d)] for i in range(d)])
        H0=acb_mat([[N[i]*int(i==j) for j in range(d)] for i in range(d)])
        g=gaussian(N,r,X,H.inv(),p);g0=gaussian(N,[acb(1)]*d,[],H0.inv(),p)
        F+=sum(g)-sum(g0)
    return S+F+ball(err),p,err

def solve(N,slots,b=80,maxorder=4):
    """List in order value, linear gradients, nonlinear gradients. None means exact zero.
    This prototype assumes positive remaining coordinates after shifts."""
    ctx.prec=max(N).bit_length()+b+110
    out=[]
    shifts=[(0,)*len(N)]+[unit(i,len(N)) for i in range(len(N))]+[a for a,*rest in slots]
    for a in shifts:
        target=sub(N,a)
        if min(target)<0:out.append(None);continue
        z,p,err=core(target,slots,b,maxorder)
        z+=sum(arb(n-j).log() for n,v in zip(N,a) for j in range(v))
        if not z.rad()<arb(2)**(-b-2):raise ArithmeticError("insufficient precision")
        out.append((z,p,err))
    return out

def cases():
    for e in [40,128,512]:
        M=1<<e
        for a in [(1,1),(2,1)]:
            yield (M,M),[(a,-1,2,256*M**(sum(a)-1))]
if __name__=="__main__":
    for N,slots in cases():
        start=time.process_time()
        out=solve(N,slots)
        elapsed=time.process_time()-start
        print(json.dumps(dict(e=N[0].bit_length()-1,a=slots[0][0],
             sec=elapsed,orders=[p for z,p,err in out],
             radius=max(float(z.rad()) for z,p,err in out),
             logs=[[z.real.str(ctx.prec,more=True),z.imag.str(ctx.prec,more=True)] for z,p,err in out])),flush=True)

