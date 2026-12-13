"""One two-variable parity stress check for the finite alias bounds."""
import mpmath as mp
mp.mp.dps=80
M=mp.mpf(128)
eta=mp.mpf('.8')
g=mp.mpf('.4')
J=(mp.exp(-(1-eta)*M)*mp.besseli(0,(1-eta)*M))**2
rho=1/(4/M+2/(eta*M))
rhop=1/(1/M+2/(eta*M)/(4*mp.cos(g/2)**2))

def tau(x,r):
    return mp.fsum(mp.exp(-2*x*mp.sin(mp.pi*h/r)**2) for h in range(r))

def check(s,r):
    alpha=int(3*M+s)
    H=[mp.exp(-s-M)]
    for k in range(1,alpha+1):
        H.append((s*H[-1]+(2*M*H[-2] if k>1 else 0))/k)
    terms=[mp.exp(-M)*M**x/mp.factorial(x)*H[alpha-x]**2 for x in range(alpha+1)]
    p=mp.fsum(terms)
    estimate=r*mp.fsum(terms[int(M)%r::r])
    ratio=abs(estimate-p)/p
    delta=min(2*s,s*(1-mp.cos(g))+eta*M*(1-mp.cos(2*g)))
    first=J*(tau(rho,r)-1)/p
    second=J*(tau(rhop,r)-1+2*tau(M,r)*mp.exp(-delta))/p
    print('singleton',s,'r',r,'relative',mp.nstr(ratio,8),'odd bound',mp.nstr(first,8) if r%2 else 'n/a','cube bound',mp.nstr(second,8))
    assert r%2==0 or ratio<=first
    assert ratio<=second
    return ratio

if __name__=='__main__':
    assert check(mp.mpf('.0001'),4)>.99
    assert check(mp.mpf('.0001'),5)<1e-7
    assert check(mp.mpf('32'),8)<1e-7
