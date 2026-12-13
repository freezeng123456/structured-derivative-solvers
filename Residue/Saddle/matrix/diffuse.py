"""Real dense exponential quadratic, valid for heterogeneous orders.
Returns log raw derivatives and monomial coefficient gradients in Arb balls.
An infeasible repeated insertion has exact value zero, encoded by None.
"""
from fractions import Fraction
from flint import arb,arb_mat,ctx

def ball(x):
    return arb(x.numerator)/x.denominator

def pack(case):
    n=case['N']; c=[Fraction(*p) for p in case['c']]
    if min(c)<=0 or min(n)<1 or any(type(x)!=int for x in n):
        raise ValueError('require positive orders and linear coefficients')
    table={}; group=[]; M=[]; reps=[]
    for i,row in enumerate(case['matrix']):
        t=tuple(Fraction(*x)/c[i]/c[j] for j,x in enumerate(row))
        if t not in table:
            table[t]=len(table); M.append(0);reps.append(i)
        g=table[t];group.append(g);M[g]+=n[i]
    Q=[[row[j] for j in reps] for row in table]
    if len(group)!=len(c) or len(c)!=len(n) or any(
        Q[i][j]!=Q[j][i] for i in range(len(Q)) for j in range(i)):
        raise ValueError('dimension or symmetry')
    return M,Q,n,c,group

def setup(case,b):
    M,Q,n,c,group=pack(case); d=len(M); total=sum(n)
    ctx.prec=total.bit_length()+b+48+3*d.bit_length()
    invc=[ball(1/x) for x in c]
    q=[[ball(x) for x in row] for row in Q]
    J=arb_mat([[x*m for x,m in zip(row,M)] for row in q])
    a=max(sum(abs(J[i,j]) for j in range(d)).upper() for i in range(d))
    if not a<arb(1)/8: raise ValueError("row norm")
    beta=max(abs(x).upper() for row in q for x in row)
    r=2/(1+(1-4*a).sqrt()); s=r-1
    # A posteriori defect of a sup-norm contraction, Newton only as accelerator.
    ones=arb_mat([[1] for m in M]); y=ones
    for it in range(ctx.prec.bit_length()+6):
        z=ones+J*y
        gap=max(abs(1/z[i,0]-y[i,0]).upper() for i in range(d))
        if gap<arb((1,-ctx.prec+16)):break
        A=arb_mat([[y[i,0]*J[i,j]+(z[i,0] if i==j else 0) for j in range(d)] for i in range(d)])
        y=(y+A.solve(arb_mat([[1-y[i,0]*z[i,0]] for i in range(d)]))).mid()
    else: raise ArithmeticError('Newton stalled')
    if not all(abs(y[i,0]-1)<arb(1)/4 for i in range(d)): raise ArithmeticError('outside saddle box')
    y=[y[i,0]+arb(0,(2*gap).upper()) for i in range(d)]
    # scale rows, avoiding a large population ratio in the linear solve
    H=[[y[i]*y[j]*J[i,j] for j in range(d)] for i in range(d)]
    B=arb_mat([[x+(i==j) for j,x in enumerate(row)] for i,row in enumerate(H)])
    G=[[x/M[j] for j,x in enumerate(row)] for row in B.inv().tolist()]
    u=[1-m*G[i][i] for i,m in enumerate(M)]
    v=[sum(x*y0 for x,y0 in zip(row,u)) for row in G]
    half=sum(m*sum(row) for m,row in zip(M,H))/2
    L=-sum(k*x.log() for k,x in zip(n,invc))-sum(m*x.log() for m,x in zip(M,y))-half-B.det().log()/2
    tol=arb((1,-b-9))
    err=total*beta**2*r**4*(9+s)/(12*(1-s)**3)
    if not err<tol:
        L+=sum(x*x*(4*x-3)/(12*m) for x,m in zip(u,M))-sum(x*y0 for x,y0 in zip(u,v))/2
        L-=sum(2*M[i]*M[j]*G[i][j]**3 for i in range(d) for j in range(i))/3
        err=5*total*beta**3*r**7/(2*(1-s)**6)
    if not err<tol:raise ArithmeticError('log bound too wide')
    L+=arb(0,err.upper())
    shifts=[(k*f*y[g]).log() for k,f,g in zip(n,invc,group)]
    # Coefficients for the two conditioned deletions. Keep falling factors exact.
    e2=beta**2*r**6*(15-10*s+6*s**2-s**3)/(1-s)**5
    K=None
    if e2<tol:
        err=e2;t=v
    else:
        err=beta**3*r**8*(105-36*s+74*s**2-31*s**3+9*s**4-s**5)/(1-s)**8
        if not err<tol:raise ArithmeticError('marker bound too wide')
        R=arb_mat([[(M[i]*v[i]+(u[i]-3*u[i]**2)/2 if i==j else
                     -u[i]*u[j]/2-M[i]*M[j]*G[i][j]**2) for j in range(d)] for i in range(d)])
        Z=arb_mat(G)
        K=(Z*R*Z).tolist()
        p=[sum(H[i][j]*K[i][j] for j in range(d))*M[i]*2 for i in range(d)]
        t=[a0+sum(x*y0 for x,y0 in zip(row,p)) for a0,row in zip(v,G)]
    return n,group,M,L,shifts,G,v,t,K,arb(0,err.upper())

def evaluate(state,b):
    n,group,M,L,shifts,G,v,t,K,err=state
    mon=[(x+err).log1p() for x in t]; pair={}
    out=[L]+[L+shift+mon[g] for shift,g in zip(shifts,group)]
    for i,g in enumerate(group):
        for j in range(i,len(n)):
            h=group[j]
            if i==j and n[i]==1:
                out.append(None);continue
            key=(min(g,h),max(g,h))
            if key not in pair:
                diag=arb(1)/M[g] if g==h else arb(0)
                z=t[g]+t[h]-G[g][h]+diag
                if K is not None:
                    z+=diag*(v[g]+v[h]-G[g][h]+diag)-2*K[g][h]
                pair[key]=(z+err).log1p()
            x=L+shifts[i]+shifts[j]+pair[key]
            if i==j:x+=(-arb(1)/n[i]).log1p()
            out.append(x)
    if not all(x is None or (x.is_finite() and x.rad()<arb((1,-b-3))) for x in out):
        raise ArithmeticError('requested tolerance not certified')
    return out
def solve(case,b):
    return evaluate(setup(case,b),b)
