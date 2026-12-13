"""Rigorous sampled lattice demonstration, python-flint 0.9.0. No floating point logs."""
from flint import arb,ctx
from math import isqrt,factorial
import json,sys,time
def solve(M,k,delta,b=64):
    """D^(8M+delta,5M) exp(c1 x^6 +c2 y^4 +c3 x²y+c4 x), evaluated at c=(M,M,M,2^-k).
    Return an interval for log of the raw mixed derivative and log of each of
    its four ordinary coefficient derivatives, and the positive score ratios.
    """
    assert M>=1 and k>=1 and delta in (0,1) and b>=1
    # First feasible index for the fourth coefficient derivative.
    m=0 if delta else max(1,4-M)
    H=b+22
    for retry in range(5):
        ctx.prec=M.bit_length()+k.bit_length()+H+104
        rho=arb(2)**(-k); lm=arb(M).log()
        r=max(1,isqrt(M//(48*H)))
        W=4*(isqrt(M*H)+1)+4*H+12*r+2
        cap=max(1,m)+(H+k-1)//k
        z=[arb(0) for _ in range(5)]
        pts=0;mass={}
        for l in range(cap+1):
            u=rho**(2*l)/factorial(2*l+delta)
            if delta==1:
                v=rho**(2*l)/factorial(2*l)
            elif l>=m:
                v=rho**(2*(l-m))/factorial(2*l-1)
            else:v=arb(0)
            for j in range(-((W-4*l)//(12*r)),(W+4*l)//(12*r)+1):
                t=j*r
                y=(M+l-4*t,M+l-3*t,M-4*l+12*t)
                if min(y)<0:continue
                pts+=1
                w=arb(r)
                for count in y:
                    if count not in mass:
                        mass[count]=(count*lm-M-arb(count+1).lgamma()).exp()
                    w*=mass[count]
                z[0]+=u*w
                for i in range(3):z[1+i]+=u*w*y[i]/M
                z[4]+=v*w
        err=arb(0,20*arb(-H).exp()/M)
        z=[u+err for u in z]
        if all(x>0 for x in z):
            score=[u/z[0] for u in z[1:]]
            score[3]*=rho**(2*m-1)
            value=arb(8*M+delta+1).lgamma()+arb(5*M+1).lgamma()+3*M+delta*rho.log()+z[0].log()
            logs=[value]+[value+u.log() for u in score]
            if max(x.rad() for x in logs)<arb(2)**(-b-2):
                return logs,score,dict(H=H,step=str(r),points=pts,precision=ctx.prec,cap=cap)
        H*=2
    raise ArithmeticError('increase precision')

def exact(M,k,delta):
    """Independent enumeration by two loop counts, no stride or rare-coordinate reduction."""
    from fractions import Fraction as Q
    z=[Q(0) for _ in range(5)]
    for j in range(5*M//4+1):
        h=5*M-4*j
        for i in range((8*M+delta-2*h)//6+1):
            s=8*M+delta-2*h-6*i
            w=Q(M**(i+j+h),factorial(i)*factorial(j)*factorial(h)*factorial(s)*2**(k*s))
            z[0]+=w
            for a,y in enumerate((i,j,h)):z[a+1]+=w*y/M
            z[4]+=w*s*2**k
    fac=factorial(8*M+delta)*factorial(5*M)
    return [arb(y.numerator*fac)/y.denominator for y in z]

if __name__=='__main__':
    for M,k in [(1,1024),(2,4096),(3,2),(19,120),(2**40,500),(2**128,4096),(2**512,10000)]:
        for delta in (0,1):
            t=time.process_time()
            logs,s,meta=solve(M,k,delta,80)
            elapsed=time.process_time()-t
            c=[arb(M)]*3+[arb(2)**(-k)]
            assert (6*c[0]*s[0]+2*c[2]*s[2]+c[3]*s[3]).contains(8*M+delta)
            assert (4*c[1]*s[1]+c[2]*s[2]).contains(5*M)
            if M<100:
                e=exact(M,k,delta)
                assert all(v.exp().overlaps(u) for v,u in zip(logs,e))
            print(json.dumps(dict(M=str(M),k=k,delta=delta,log_intervals=[v.str(ctx.prec,more=True) for v in logs],
                    score=[x.str(28) for x in s],radius=max(float(v.rad()) for v in logs),
                    exact_overlap=True if M<100 else None,sec=elapsed,**meta)),flush=True)
