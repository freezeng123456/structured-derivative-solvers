"""Independent arithmetic checks. No implication of a runtime benchmark or formal verification."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import combinations, product
from functools import lru_cache
from math import comb, factorial, prod
getcontext().prec=250

@lru_cache(maxsize=None)
def lf(n):
    assert n>10**6
    u=D(n)
    # Constant term cancels from every (k-1)-st difference, k >= 2.
    return (u+D('0.5'))*u.ln()-u+1/(12*u)-1/(360*u**3)

@lru_cache(maxsize=None)
def delta(k,s,M):
    if not s: return D(0)
    N,t=M**k,M**(k-1)*s
    value=sum(((-1)**(k-1-r))*comb(k-1,r)*
              (lf(N+(r+1)*t)-lf(t)-lf(N+r*t)) for r in range(k))
    main=D((-1)**k*factorial(k-2)*s**k)
    assert abs(value-main)<=D(factorial(k)*s**(k+1))/M
    return value

def polarization(M,*forms):
    k=len(forms)
    return sum((-1)**(k-j)*delta(k,sum(sub),M)
               for j in range(k+1) for sub in combinations(forms,j))

for a,b,c in [(2,3,5),(4,6,7),(3,5,12),(1,2,1),(2,5,1)]:
    B=((c+1)**2).bit_length()
    M=4096*(4*(B+1)*(a+1)*(c+1))**5
    nsol=0
    err=mass=D(0)
    for x,y in product(range(c+1),range(c//b+1)):
        z=c-b*y
        value=(-polarization(M,B*a*x,x,a*x,x)
               -16*polarization(M,B*a*x,x,z)-24*polarization(M,B*z,z))
        err=max(err,abs(value+48*B*(a*x*x-z)**2))
        if a*x*x==z: nsol+=1
        mass+=value.exp()
    assert err<1
    assert (mass/2>D(1)/8 if nsol else 3*mass/2<D(1)/8)
    print(f'gap {(a,b,c)} solutions={nsol} max_log_error={err:.3E} sum={mass:.3E}')

def histogram(a,c,T,p):
    m,A=len(a),max(a)
    L=max(max(x.numerator.bit_length(),x.denominator.bit_length()) for x in c)
    C=(2**L*(T+1))**(1+2*m*A**2)
    h=p+8+max((T+1)**m*C,(T+1)**2*2**L).bit_length()
    M=1<<h
    n=[int(w*M**j) for j,w in zip(a,c)]
    numZ=numH=0
    for k in product(*(range(T//j+1) for j in a)):
        t=sum(j*e for j,e in zip(a,k))
        if t<=T:
            numH+=prod(comb(v,e) for v,e in zip(n,k))
            if t==T:
                numZ+=prod(w**e/factorial(e) for w,e in zip(c,k))
    assert numZ>0
    err=abs(Q(numH,M**T)/numZ-1)
    assert err<Q(1,2**(p+6))
    print(f'histogram a={a} T={T} p={p} exact_relative_error={float(err):.3e}')

for a,c,T in [((2,3),(Q(1,7),Q(19)),11),
              ((1,3,3),(Q(5,7),Q(1,89),Q(6)),8),
              ((3,4),(Q(1,71),Q(133)),9)]:
    histogram(a,c,T,30)
