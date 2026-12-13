"""Two exact tests for PhaseCrit.md.  Python >=3.9, no packages. Run without -O."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from math import comb, factorial as fac, isqrt, prod
import csv
import sys

if not __debug__:
    raise RuntimeError("Run without -O to keep the checks enabled")
getcontext().prec = 22
N, M, K = 361, 1024, 80
P, R, L = -1431, 1040, 1769
assert P*P + R*R == L*L
# (real, imaginary, positive magnitude, denominator) for each coefficient.
one = (1, 0, 1, 1)
sign = (((1,1,0,0), (0,0,1,1), (1,0,1,0)), (N,N,N),
        (one,one,one,(-1,0,1,1)), 20, 1, Q(N,2), Q(1,2))
rare = (((1,1,0,0,0), (2,0,1,1,0), (0,0,0,1,2)), (2*M,3*M+1,3),
        ((P,R,L,L),one,(M,0,M,1),(0,1,1,2**K),(1,0,1,2)), 64, 4, Q(M), Q(1,5))

# x = arctan(1040/1431)/pi = 1/4 - arctan(391/2471)/pi.
def atan_bounds(x):
    series = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(12))
    return series, series + x**25/25

a,b = atan_bounds(Q(391,2471))
p,q = atan_bounds(Q(1,2))
v,w = atan_bounds(Q(1,3))
lo,hi = Q(1,4)-b/(4*(p+v)), Q(1,4)-a/(4*(q+w))
assert Q(1,5) < lo < hi < Q(1,5) + Q(1,16*4*8*5)

def mul(z, x, y, mag, den=1):
    """Multiply a Gaussian summand and its absolute mass by a scaled phase."""
    a,b,c = z
    t = (a*x-b*y, a*y+b*x, c*mag)
    assert all(n%den == 0 for n in t)
    return tuple(n//den for n in t)

def add(u,v,scale=1):
    return tuple(x+scale*y for x,y in zip(u,v))

def power(s):
    if not s:
        return 1,0
    a,b = power(s//2)
    a,b = a*a-b*b,2*a*b
    return (a*P-b*R,a*R+b*P) if s%2 else (a,b)

def terms(case, beta, backward):
    """All terms on beta, keeping alpha! throughout, including on shifted targets."""
    u,v,w = beta
    factor = prod(map(fac,case[1]))
    if case is sign:
        for s in range(max(0,v-w), min(v,u-w+v)+1):
            y = (w-v+s,u-w+v-s,v-s,s)
            den = prod(map(fac,y))
            assert factor%den == 0
            mass = factor//den
            yield y, ((-1)**s * mass,0,mass)
        return

    # Extra common denominator L^(2M) * 2^(3K+1). One short recurrence
    # per rare slice, reversed and initialized independently for shifted targets.
    for b in range(w//2+1):
        a = w-2*b
        stop = min(u,(v-a)//2)
        s = stop if backward else 0
        t = v-a-2*s
        den = fac(s)*fac(u-s)*fac(t)*fac(a)*fac(b)
        assert factor%den == 0
        mass = factor//den * M**t * L**(2*M-s) * 2**(3*K+1-K*a-b)
        re,im = power(s)
        z = (mass*re,mass*im,mass*L**s)
        for _ in range(a):
            z = mul(z,0,1,1)
        for j in range(stop+1):
            yield (s,u-s,t,a,b), z
            if j == stop:
                break
            if backward:
                num,den = s*M*M, (u-s+1)*(t+1)*(t+2)
                z = mul(z,num*P,-num*R,num*L,den*L)
                s,t = s-1,t+2
            else:
                num,den = (u-s)*t*(t-1), (s+1)*M*M
                z = mul(z,num*P,num*R,num*L,den*L)
                s,t = s+1,t-2

def norm(z,S):
    return (D(z[0]**2+z[1]**2).sqrt()/D(S)) if z[:2] != (0,0) else D(0)

def square(z):
    return z[0]**2 + z[1]**2

def test(name,case):
    A,alpha,coeff,h,delta,lam,u = case
    free = 3 if case is sign else 2   # zero-based indices
    r = 1 + delta*(isqrt(lam//h)//delta)
    eta = Q(1,16*delta)
    assert r*u > Q(1,4) and (r*u)%1 == 0 and u >= 4*eta  # stride rule 3
    strides = (r,2*r-1)
    assert strides == ((4,7) if case is sign else (5,9))
    root = isqrt(int(h*lam))
    W = root + (root*root < h*lam) + h+1
    def keep(y,d):
        return ((y[free]-int(lam))%d == 0 and abs(y[free]-lam) <= W
                and (case is sign or y[3] <= h+1))

    # Full sum plus both padded grids. Coordinates store Re, Im, sum of moduli.
    zero = (0,0,0)
    base = [[zero]*3 for _ in range(1+len(coeff))]
    for y,z in terms(case,alpha,False):
        for out in range(len(base)):
            term = z
            if out:
                a,b,c,d = coeff[out-1]
                k = y[out-1]*d
                term = mul(z,k*a,-k*b,k*c,c*c)   # y_j / c_j
            for col,d in enumerate((1,*strides)):
                if not col or keep(y,d):
                    base[out][col] = add(base[out][col],term,d)

    if case is sign:
        S = fac(N)*comb(2*N,N)
        J = -fac(N)*N*(-1)**(N//2)*comb(N-1,N//2)
        assert base[0][0] == (0,0,S)
        assert [row[0] for row in base[1:]] == [(i,0,N*S//2) for i in (J,-J,-J,-J)]
        assert square(base[0][1])*100000**2 > (99999*S)**2
        assert (2039066*S)**2 < square(base[0][2])*10**16 < (2039067*S)**2
    else:
        true,old,new = base[0]
        S = true[2]
        assert square(add(old,true,-1))*100**2 > (99*S)**2
        assert square(add(new,true,-1))*100**2 < S**2

    # Independently enumerate each translated fiber with its correct residue.
    for out,row in enumerate(base):
        shift = tuple(int(j+1==out) for j in range(len(coeff)))
        beta = tuple(n-sum(x*y for x,y in zip(a,shift)) for n,a in zip(alpha,A))
        counts,check = [0]*3,[zero]*3
        wrong = zero
        for y,z in terms(case,beta,True):
            for col,d in enumerate((1,*strides)):
                window = (abs(y[free]-(lam-shift[free])) <= W and
                          (case is sign or y[3] <= h+1-shift[3]))
                pick = (y[free]-int(lam)+shift[free])%d == 0 and window
                if not col or pick:
                    check[col] = add(check[col],z,d)
                    counts[col] += 1
            if out == free+1 and window and (y[free]-int(lam))%r == 0:
                wrong = add(wrong,z,r)
        assert check == row
        S = row[0][2]
        if out == free+1:
            assert square(add(wrong,row[1],-1)) > S*S  # intentionally stale residue
        for col,d in enumerate(strides,1):
            out_csv.writerow((name,'d'+str(out) if out else 'value',d,counts[0],counts[col],
                 format(norm(row[0],S),'.11e') if row[0][:2]!=(0,0) else '0',
                 format(norm(add(row[col],row[0],-1),S),'.11e'),
                 format(D(row[col][2])/D(S),'.11e')))

if __name__ == '__main__':
    out_csv = csv.writer(sys.stdout,lineterminator='\n')
    out_csv.writerow(('case','output','stride','full_terms','grid_terms','abs_true_over_S',
                      'abs_error_over_S','grid_mass_over_S'))
    test('sign',sign)
    test('forced',rare)
