"""Small internal cross-check using a coefficient expansion for all non-linear terms.
Only the deterministic development examples below are used. See Audit.md.
Run with ../../flintenv/bin/python -B audit_spot.py
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial
from flint import arb, ctx
import phase, taylor, hermite, reference

def example(E, large):
    M, T = 2**E, 2**(E//2)
    n = [M, 5*M//4]
    q = [F(n[0],32),-F(n[1],32)] if large else [F(-1,M),F(1,M)]
    a = [[2*T,0],[T+5,T-5],[0,2*T]]
    w = [F(-1,64*M), F(1,64*M), F(-1,64*M)]
    c = [n[i]-2*q[i]-sum(row[i]*rate for rate,row in zip(w,a)) for i in range(2)]
    packed = lambda vals: [[z.numerator,z.denominator] for z in vals]
    return dict(N=n, c=packed(c), q=packed(q), a=a, w=packed(w))

def tiny_quadratics(data, E):
    ctx.prec = 520
    M = 1<<E
    N = data['N']
    C,Q,W = ([arb(x)/y for x,y in data[k]] for k in ('c','q','w'))
    weights = Q+W
    terms = [[2,0],[0,2]]+data['a']
    @lru_cache(None)
    def falling(i, s):
        n = N[i]
        assert 0<=s<=8*(1<<(E//2))
        powers = [s]
        val = s*(arb(n)/C[i]).log()
        for k in range(1,11):
            numerator = s**(k+1)-sum(comb(k+1,r)*powers[r] for r in range(k))
            powers.append(numerator//(k+1))
            val -= arb(powers[-1])/(k*n**k)
        return (val+arb(0,arb(1)/M**4)).exp()
    prefactor = sum(n*c.log() for n,c in zip(N,C))
    out = []
    for marker in [[0,0],[1,0],[0,1]]+terms:
        coeff = arb(0)
        for counts in product(range(4),repeat=len(weights)):
            if sum(counts)>3:
                continue
            v = arb(1)
            for k,w in zip(counts,weights):
                v *= w**k/factorial(k)
            for i,z in enumerate(marker):
                v *= falling(i,z+sum(k*a[i] for k,a in zip(counts,terms)))
            coeff += v
        out.append(prefactor+(coeff+arb(0,arb(30)/M**4)).log())
    return out

def check(E, large):
    print('E', E, 'large q', large)
    data = example(E, large)
    b = E+20
    exact = None if large else tiny_quadratics(data, E)
    solutions = []
    unit = arb((1,-b-4))
    for mod in [phase, taylor, hermite, reference]:
        result = mod.solve(data,b)
        assert len(result)==8
        assert all(z.is_finite() and z.rad() <= unit for z in result)
        assert all(x.overlaps(y) for old in solutions for x,y in zip(result,old))
        if exact is not None:
            assert all(x.contains(y) for x,y in zip(result,exact))
        solutions.append(result)
        print(mod.__name__, 'max radius / allowance', float(max(z.rad() for z in result)/unit))
    print('all markers overlap', 'independent enclosure contained' if exact else '')
if __name__ == '__main__':
    check(72,False)
    check(120,False)
    check(72,True)
