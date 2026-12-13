"""Development inputs, excluded from the blind comparison."""
from fractions import Fraction as F
def test_case(E=72,d=3,r=2):
    M=2**E;T=2**(E//2); N=[M+i*1234567 for i in range(d)]
    q=[F(v*(-1)**i,32+5*i) for i,v in enumerate(N)]
    a=[[(T//(i+j+3))+19*j+1 for j in range(d)] for i in range(r)]
    w=[F((-1)**j,M*(64+4*j)) for j in range(r)]
    c=[n-2*h-sum(x*e[j] for x,e in zip(w,a)) for j,(n,h) in enumerate(zip(N,q))]
    conv=lambda items:[[z.numerator,z.denominator] for z in items]
    return dict(N=N,c=conv(c),q=conv(q),a=a,w=conv(w))
if __name__=='__main__':
    from taylor import solve
    import time
    for e,d,r in [(72,2,1),(72,4,3),(120,6,3)]:
        t=time.process_time()
        out=solve(test_case(e,d,r),e+20)
        print(len(out),time.process_time()-t, max(float(x.rad()) for x in out),out[0].str(15))
