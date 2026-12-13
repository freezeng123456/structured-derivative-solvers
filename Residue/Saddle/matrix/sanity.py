from fractions import Fraction as F
from toy import enc
import diffuse,taylor,control.hermite as hermite
def make(d,mode,e):
    N=[3+(i%2) for i in range(d)];N[d//2]=2**e+19
    if mode=='group':N=[a+2**(e-1) for a in N]
    c=[F(17+i,5+i) for i in range(d)]
    rows=[[x*y*(F(-1,64*sum(N)) if mode=='group' else F((-1)**(i+j+1)*(3+i*j),64*d*d*sum(N))) for j,y in enumerate(c)] for i,x in enumerate(c)]
    return dict(N=N,c=list(map(enc,c)),matrix=[list(map(enc,row)) for row in rows])
for d,mode,e in [(3,'group',90),(3,'mixed',82),(6,'mixed',104),(9,'group',140)]:
    a=make(d,mode,e)
    for b in (112,2*e+6):
        p=diffuse.solve(a,b)
        t=taylor.solve(a,b+30)
        assert all(x.overlaps(y) for x,y in zip(p,t))
        if b==112:
            h=hermite.solve(a,b)
            assert all(x.overlaps(y) for x,y in zip(h,t))
        print(d,mode,e,b,len(p),max(float(abs(x.mid()-y.mid())) for x,y in zip(p,t)),max(float(x.rad()) for x in p))
