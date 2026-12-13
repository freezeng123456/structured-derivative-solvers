"""Exact rational checks for ScoreCrit.md. Python 3.9+, standard library only."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

def mm(A, B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
def mv(A, x):
    return [sum(b*y for b,y in zip(row,x)) for row in A]
def inv(A):
    n=len(A)
    M=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n):
            if i!=j:
                M[j]=[x-M[j][i]*y for x,y in zip(M[j], M[i])]
    return [r[n:] for r in M]
def plus(h,i,k=1):
    return tuple(x+k*(i==j) for j,x in enumerate(h))
def c3(t):
    return 5*t**3*(3+t)*(1+2*t)/(1-t)**8

def constants(theta, s):
    b=theta/(1-theta)
    C2=5*theta**2*(3-2*theta)*(1+theta)*(1-theta)**4/(1-2*theta)**8
    C1=theta*(1-theta)*C2
    assert C1==(1-theta)**2*c3(b)
    if b: assert C2==(1-theta)*(1+b)/b*c3(b)
    if s is None: return [C1,C2],None
    q=1+s
    return [C1,C2],[q*c3(s),q**3*c3(s)/s] if s else [0,0]

def check(name,N,Ga,w,s=None):
    D=range(len(N)); zero=(0,)*len(N); m=min(N)
    Ga=[[F(g) for g in row] for row in Ga]
    w=[F(y) for y in w]
    c=[(N[i]-sum(Ga[i]))/w[i] for i in D]
    Q=[[Ga[i][j]/w[i]/w[j] for j in D] for i in D]
    r=[c[i]*w[i]/N[i] for i in D]
    theta=max(sum(abs(x) for x in Ga[i])/N[i] for i in D)
    alpha=max(sum(abs(Q[i][j])*N[j]/(c[i]*c[j]) for j in D) for i in D)
    assert theta < F(1,2)
    if s is not None:
        assert 0<=s<1 and alpha <= s/(1+s)**2 and max(r)<=1+s
    C,Craw=constants(theta,s)
    G=inv([[Ga[i][j]+(N[i] if i==j else 0) for j in D] for i in D])
    g=[G[i][i] for i in D]
    u=[1-N[i]*g[i] for i in D]
    v=mv(G,u)
    R=[[N[i]*v[i]+(u[i]-3*u[i]**2)/2 if i==j
        else -u[i]*u[j]/2-N[i]*N[j]*G[i][j]**2 for j in D] for i in D]
    K=mm(mm(G,R),G)
    k=mv(G,[2*sum(K[i][j]*Ga[j][i] for j in D) for i in D])
    @lru_cache(None)
    def coeff(h):
        a=mv(G,h)
        z=[v[i]-a[i] for i in D]
        rhs=[(v[i]+g[i])*h[i]-N[i]*sum(G[i][j]**2*h[j] for j in D)
             +N[i]*a[i]**2-h[i]*a[i] for i in D]
        corr=mv(G,rhs)
        xi=[k[i]-sum((2*K[i][j]+v[i]*v[j])*h[j] for j in D)+corr[i] for i in D]
        return z,xi
    nh=0
    for h in product(*(range(n+1) for n in N)):
        z,xi=coeff(h); nh+=1
        for i in D:
            zc,xc=coeff(plus(h,i))
            assert N[i]*z[i]+sum(Ga[i][j]*zc[j] for j in D)==-h[i]
            assert N[i]*xi[i]+sum(Ga[i][j]*xc[j] for j in D)==(N[i]*z[i]+h[i])*z[i]
    @lru_cache(None)
    def T(a):
        if any(y<0 for y in a): return F(0)
        if not any(a): return F(1)
        i=next(j for j in D if a[j])
        b=plus(a,i,-1)
        return c[i]*T(b)+sum(b[j]*Q[i][j]*T(plus(b,j,-1)) for j in D if b[j])
    assert T(N)>0
    def exact(i,j=None):
        a=plus(N,i,-1)
        ans=N[i]/w[i]
        if j is not None:
            ans*=a[j]/w[j]; a=plus(a,j,-1)
        return ans*T(a)/T(N)
    t=[v[i]+k[i] for i in D]
    largest=F(0); used=0
    for i in D:
        a1=1+t[i]; e1=exact(i)
        assert e1>=1/(1+theta)
        def test(a,e,degree,rs):
            nonlocal largest,used
            err=abs(a-e)*m**3
            assert err<=C[degree-1]
            if C[degree-1]: largest=max(largest,err/C[degree-1])
            if Craw is not None:
                assert err*rs<=Craw[degree-1]
            used+=1
        test(a1,e1,1,r[i])
        ap=c[i]*w[i]*a1; ex=c[i]*w[i]*e1
        for j in D:
            a2=1+t[i]+t[j]-G[i][j]-2*K[i][j]; e2=exact(i,j)
            zc,xc=coeff(plus(zero,i))
            assert a2==a1+zc[j]+xc[j]+v[i]*zc[j]
            assert e2>=(1-F(i==j,N[j]))/(1+theta)**2
            if i==j and N[i]==1: assert e2==0
            test(a2,e2,2,r[i]*r[j])
            ap+=Ga[i][j]*a2; ex+=Ga[i][j]*e2
        assert ap==ex==N[i]
    print(f'{name} N={N} theta={float(theta):.5f} alpha={float(alpha):.5f} histories={nh} marks={used} largest error/balanced bound={float(largest):.6f}')

def scalar(n,s):
    # Recurrence for D^j exp(n(1+s)z - sn z^2/2) at z=0, tilt w=1.
    ratio=F(1,n*(1+s))
    for j in range(2,n+1):
        ratio=1/(n*(1+s)-(j-1)*n*s*ratio)
    m1=n*ratio
    m2=((1+s)*m1-1)/s
    a=1-s/(n*(1-s)**2)+s*s*(3+2*s)/(n*n*(1-s)**5)
    b=((1+s)*a-1)/s
    use=(b-m2)*n**3/((1+s)*c3(s)/s)
    assert use==(a-m1)*n**3/c3(s)
    assert 0<use<1
    print(f'scalar negative, s={s}, m={n}, error/sharp bound={float(use):.10f}')
    return use

if __name__=='__main__':
    check('independent',(2,3),[[0,0],[0,0]],[2,3],F(0))
    check('signed',(3,4,5),[['1/5','-1/10','1/20'],['-1/10','1/6','1/12'],
                          ['1/20','1/12','-1/4']],[2,'3/2','1/3'],F(1,3))
    check('exhausted',(1,2,4),[[0,'1/20','-1/25'],['1/20',0,0],['-1/25',0,'1/4']],
          ['1/3',4,5],F(1,4))
    check('large row',(3,5),[['3/4','-1/6'],['-1/6','-1/2']],[3,7])
    check('positive',(10,),[[4]],[5])
    vals=[scalar(n,F(1,10)) for n in (16,64,256,1024)]
    assert vals==sorted(vals)
    print('All rational checks passed.')
