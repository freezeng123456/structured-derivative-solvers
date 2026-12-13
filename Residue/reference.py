"""Independent exact recurrence and high-precision degree Fourier integral.
Requires python-flint 0.9, one thread. No solver imports."""
import math,json,sys,time
from flint import fmpz,fmpz_poly,arb,acb,arb_mat,ctx
def read(path):
    with open(path) as f: v=f.read().split()
    n=int(v[0]);assert len(v)==1+5*n
    return [list(map(int if j==0 else float,v[1+j*n:1+(j+1)*n])) for j in range(5)]

def exact(data):
    aa,b,d,u,v=data;n=len(aa)
    ctx.prec=240
    # The integer scaling of a singleton, or either endpoint of an edge, is q.
    q=max(x.as_integer_ratio()[1] for row in data[1:] for x in row)
    b,d,u,v=[[int(x*q)*c for x in row] for c,row in zip((1,q,1,1),(b,d,u,v))]
    def act(p,i,rev=False):
        c,e=(v[i],u[i]) if rev else (u[i],v[i])
        r=s=fmpz_poly([])
        for j in range(aa[i]):
            h=p*b[i]+p.left_shift(1)*c+p.derivative()*e
            s,r,p=r,p,h+r*(j*(d[i]-u[i]*v[i]))
        return p,r,s
    right=[None]*n;p=fmpz_poly([1])
    for i in reversed(range(n)):
        right[i]=p;p=act(p,i,True)[0]
    total=p[0]; assert total>0
    fac=[fmpz(1)]
    for j in range(sum(aa)):fac.append(fac[-1]*(j+1))
    def pair(x,y,cross=False):
        return sum(x[j]*y[j]*fac[j]*(j if cross else 1) for j in range(min(len(x),len(y))))
    p=fmpz_poly([1]);prev=0
    g=[[] for _ in range(4)]
    for i,a in enumerate(aa):
        p,r,s=act(p,i)
        assert pair(p,right[i])==total
        z=pair(p,right[i],True)
        gb=b[i]*a*pair(r,right[i]);gd=d[i]*(a*(a-1)//2)*pair(s,right[i])
        gu=(a*total-gb-2*gd+z-prev)//2
        gv=gu-z+prev
        assert gb+2*gd+gu+gv==a*total
        for h,value in zip(g,[gb,gd,gu,gv]):h.append(arb(value)/total)
        prev=z
    return [arb(total).log()-sum(aa)*arb(q).log()]+sum(g,[]),{'integer_bits':total.bit_length()}

def tilt(data):
    aa,b,d,u,v=data
    t=[math.sqrt(a/x) for a,x in zip(aa,d)]
    for k in range(300):
        h=[b[i]+d[i]*t[i]+sum(t[j]*u[min(i,j)]*v[max(i,j)] for j in range(len(t)) if j!=i) for i in range(len(t))]
        t=[math.sqrt(a*z/y) for a,z,y in zip(aa,t,h)]
    return t

def local(a,c,s,mu,w,idx,period,hmax,sign,L):
    # x tracks open endpoints to be matched, y positions newly opened.
    # [x^h y^k] exp(xy) E(exp((cx+ay)g)); multiply by h! for contraction.
    M=[arb(0)]*(2*L+3)
    for h in range(hmax+1):
        z=acb(0,2*arb.pi()*h/period)
        g=z.exp()-1
        val=((2*mu+w)*g+mu*g*g+s*(sign*(1+g)-1)-idx*z).exp()
        val*= (1 if h==0 else 2)/arb(period)
        for j in range(len(M)):
            M[j]+=val.real
            val*=g
    fact=arb(1)
    for j in range(len(M)):
        M[j]=M[j]*fact
        fact*=a/(j+1)
    mats=[]
    for offset in (0,1,2):
        last=None;row=[]
        for j in range(2*L+1):
            y=M[j]
            if offset>0:y+=(offset*(j+1))*M[j+1]/a
            if offset==2:y+=(j+1)*(j+2)*M[j+2]/(a*a)
            row.append(y*sign**offset)
        vals=[];ratio=c/a
        for h in range(L+1):
            vals.extend(row[:L+1])
            if h==L:break
            new=[ratio*((k+1)*row[k+1]-(h*last[k] if h else 0))+
                 (row[k-1] if k else 0) for k in range(len(row)-1)]
            last,row=row,new
        mats.append(arb_mat(L+1,L+1,vals))
    return mats
def fourier(data,H=96):
    alpha,b,d,u,v=data;n=len(b)
    H=max(H,math.ceil(52+sum(math.log(4*math.pi*k)/2 for k in alpha)))
    ctx.prec=320
    t=list(map(arb,tilt(data)))
    b,d,u,v=[list(map(arb,row)) for row in (b,d,u,v)]
    a=[x*y for x,y in zip(u,t)]; c=[x*y for x,y in zip(v,t)]
    mu=[x*y*y/2 for x,y in zip(d,t)]; s=[x*y for x,y in zip(b,t)]
    w=[sum(a[min(i,j)]*c[max(i,j)] for j in range(n) if j!=i) for i in range(n)]
    # All constants in the certificate below are checked with ball arithmetic.
    assert min(mu)*(1-arb(1).cos())>H
    assert min(a[i]*c[j] for i in range(n) for j in range(i+1,n))*(1+arb(1).cos())>H
    eta=3.7*min(float(x/y) for x,y in zip(mu,w))
    assert all((2*(1+arb(.5).cos())*x)>eta*y for x,y in zip(mu,w))
    L=math.ceil((H+1)/math.log1p(eta))
    assert (arb(1)+eta).log()*(L+1)>H
    periods=[];hmax=[]
    for idx,x,y,z in zip(alpha,mu,s,w):
        mean=2*x+y+z
        P=2*math.ceil((2*math.sqrt(idx*H)+2*H+10)/2)
        for q in [idx+P-2,idx-P]:
            if q>0:
                assert (q*(arb(q)/mean).log()+mean-q)/2>H
        assert idx-P>0 and idx-P<mean<idx+P-2
        periods.append(P)
        k=math.floor(float(arb(P)/(4*arb.pi())*(1-H/x).acos()))
        while not (x*(1-(4*arb.pi()*(k+1)/P).cos())>H):k+=1
        assert 2*arb.pi()*k/P<.5
        hmax.append(k)
    ctx.prec=4*L+260
    vec=arb_mat(1,L+1,[1]+[0]*L); unit=vec.transpose()
    def branch(sign):
        m=[local(a[i],c[i],s[i],mu[i],w[i],alpha[i],periods[i],hmax[i],sign,L) for i in range(n)]
        right=[None]*n;r=unit
        for i in reversed(range(n)):
            right[i]=r;r=m[i][0]*r
        vals=[r[0,0]]; left=vec
        for i,(A,B,C) in enumerate(m):
            h=left*B
            vals.extend([(h*right[i])[0,0],((left*C)*right[i])[0,0]])
            for j in range(i+1,n):
                vals.append(((h*m[j][1])*right[j])[0,0])
                h=h*m[j][0]
            left=left*A
        return vals
    p=branch(1);q=branch(-1); parity=(-1)**sum(alpha)
    err=(2*n+2)*arb(-H).exp()
    vals=iter([x+parity*y+arb(0,err) for x,y in zip(p,q)])
    prob=next(vals); assert prob>0
    out=prob.log()+sum(mu)+sum(s)+sum(w)/2+sum(arb(idx+1).lgamma()-idx*tt.log() for idx,tt in zip(alpha,t))
    gb=[];gd=[];gu=[arb(0) for _ in range(n)];gv=gu.copy()
    for i in range(n):
        gb.append(s[i]*next(vals)/prob);gd.append(mu[i]*next(vals)/prob)
        for j in range(i+1,n):
            z=a[i]*c[j]*next(vals)/prob
            gu[i]+=z;gv[j]+=z
    return [out]+gb+gd+gu+gv,dict(H=H,L=L,period=periods,half_width=hmax)
def solve(data):
    tic=time.time();a=data[0];n=len(a)
    vals,meta=(exact(data) if max(a)<=512 else fourier(data))
    for j,x in enumerate(vals):
        if j in (3*n,3*n+1): assert x==0
        elif j: assert x>0 and x.rad()<x*arb('1e-14'),(j,x.str(10))
        else:assert x.rad()<arb('1e-14'),x.str(12)
    for i in range(n):
        assert (vals[i+1]+2*vals[i+1+n]+vals[i+1+2*n]+vals[i+1+3*n]).contains(a[i])
    meta['sec']=time.time()-tic
    return dict(ref=[x.mid().str(45,radius=False) for x in vals],meta=meta)
if __name__=='__main__':
    for f in sys.argv[1:]:
        z=solve(read(f))
        with open(f+'.ref','w') as h:json.dump(z,h)
        print(f,z['meta'],flush=True)
