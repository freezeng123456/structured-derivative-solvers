from fractions import Fraction as F
from math import prod
def enc(f):
    return [f.numerator,f.denominator]
def case(d,e=72,structured=False):
    M=1<<e
    n=[M+i*(1<<(e//2))+9 for i in range(d)]
    scale=[F(7+i,5+i) for i in range(d)]
    c=[s*63/64 for s in scale]
    q=[[x*y*F(1 if structured else (-1)**(i*j+1),64*sum(n)) for i,x in enumerate(scale)] for j,y in enumerate(scale)]
    return dict(N=n,c=list(map(enc,c)),matrix=[list(map(enc,row)) for row in q])
if __name__=='__main__':
    import inverse,time
    for d in [2,6,16,48]:
        a=case(d);t=time.process_time();s=inverse.setup(a,100)
        v=inverse.evaluate(s,100)
        print(d,len(v),s[-1],float(s[-2]),time.process_time()-t,max(float(x.rad()) for x in v),v[0].str(20))
