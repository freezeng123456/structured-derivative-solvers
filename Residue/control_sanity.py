"""Finite three-variable identity check at one Markov-cone point."""
import math as m
import itertools
import numpy as np

def mass(x,k):
    if k<0:return 0.
    return m.exp(-x)*x**k/m.factorial(k)

def local(s,mu,q):
    return m.fsum(mass(s,q-2*k)*mass(mu,k) for k in range(q//2+1))

def direct(alpha,s,mu,e):
    total=[]
    for a,b,c in itertools.product(*(range(max(alpha)+1) for _ in range(3))):
        q=alpha-np.array([a+b,a+c,b+c])
        if min(q)<0:continue
        p=mass(e[0,1],a)*mass(e[0,2],b)*mass(e[1,2],c)
        total.append(p*m.prod(local(x,y,z) for x,y,z in zip(s,mu,q)))
    return m.fsum(total)

def markov(alpha,s,t,d,u,v):
    r=v/u
    delta=r-np.r_[r[1:],0.]
    A=np.cumsum(u*t)
    f=[1.]
    for i in range(3):
        p=u[i]*t[i]/A[i]
        extra=(d[i]-u[i]*v[i])*t[i]**2/2
        g=[]
        for k in range(sum(alpha[:i+1])+1):
            g.append(m.fsum(f[k-z]*local(s[i],extra,alpha[i]-z)*m.comb(k,z)*p**z*(1-p)**(k-z) for z in range(max(0,k+1-len(f)),k+1)))
        f=[m.fsum(mass(delta[i]*A[i]**2/2,j)*g[l+2*j] for j in range((len(g)-1-l)//2+1)) for l in range(len(g))]
    return f[0]

def taylor(alpha,s,mu,e):
    f=[1.]
    for i in range(3):
        A,B,C=e[:i,i].sum(),e[:i,i+1:].sum(),e[i,i+1:].sum()
        nxt=[]
        for l in range(sum(alpha[:i+1])+1 if i<2 else 1):
            p=m.fsum(mass(A,a)*mass(B,z)*mass(C,l-z)*f[a+z]*local(s[i],mu[i],alpha[i]-a-l+z) for z in range(min(l+1,len(f))) for a in range(len(f)-z))
            nxt.append(p/mass(B+C,l))
        f=nxt
    return f[0]

if __name__=='__main__':
    alpha=np.array([7,8,6])
    t=np.array([1.4,1.3,1.7])
    u=np.array([1.,1.2,.8])
    v=np.array([1.,.9,.5])
    d=np.array([1.,1.5,.8])
    b=np.array([.7,.9,1.1])
    s=t*b
    e=np.triu(np.outer(u*t,v*t),1)
    mu=d*t*t/2
    ref=direct(alpha,s,mu,e)
    values=[markov(alpha,s,t,d,u,v),taylor(alpha,s,mu,e)]
    print('enumeration',ref,'Markov and Taylor',values)
    assert max(abs(x/ref-1) for x in values)<2e-14
