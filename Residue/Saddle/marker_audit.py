"""Read-only checks for the frozen diffuse.py. Run with python-flint 0.9.0, -B."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import sys
from flint import arb, ctx
import flint

MATRIX = Path(__file__).resolve().parent / "matrix"
sys.path.insert(0, str(MATRIX))
import diffuse
import race


def dyadic(x):
    m, e = x.man_exp()
    return int(m) * F(2)**int(e)


def ball(x):
    return arb(x.numerator) / x.denominator


def enc(x):
    return [x.numerator, x.denominator]


def verify_manifests():
    for file in (MATRIX / 'FROZEN.sha256', MATRIX / 'heldout/SHA256SUMS'):
        for line in file.read_text().splitlines():
            digest, name = line.split()
            assert sha256((file.parent / name).read_bytes()).hexdigest() == digest
        print(file.name, "verified")


def setup(case, b):
    # Read the local variables of setup at return. No timing measurements.
    info = {}
    def capture(frame, event, arg):
        if frame.f_code is diffuse.setup.__code__:
            if event == 'return':
                info.update(frame.f_locals)
            return capture
    old = sys.gettrace()
    try:
        sys.settrace(capture)
        state = diffuse.setup(case, b)
    finally:
        sys.settrace(old)
    n, group, M = state[:3]
    y, gap = info['y'], dyadic(info['gap'])
    y0 = [dyadic(x.mid()) for x in y]
    rows = case['matrix']
    c = list(map(lambda p: F(*p), case['c']))
    A = [[F(*x)/c[i]/c[j] for j, x in enumerate(row)] for i, row in enumerate(rows)]
    d = len(n)
    assert len(A) == d == len(c) and all(len(row) == d for row in A)
    assert all(A[i][j] == A[j][i] for i in range(d) for j in range(d))
    assert all((A[i] == A[j]) == (group[i] == group[j]) for i in range(d) for j in range(d))
    assert all(m == sum(k for k, h in zip(n, group) if h == g) for g, m in enumerate(M))
    assert max(sum(abs(a)*k for a, k in zip(row,n)) for row in A) <= dyadic(info['a']) < F(1,8)
    assert max(abs(a) for row in A for a in row) <= dyadic(info['beta'])
    assert all(abs(x-1) < F(1,4) for x in y0)
    for i, g in enumerate(group):
        z = 1 + sum(a*k*y0[h] for a, k, h in zip(A[i], n, group))
        assert z > 0 and abs(1/z-y0[g]) <= gap
        assert dyadic(y[g].rad()) >= 2*gap
    return state, y


def exact_checks(name, n, c, q, bits, flat=None):
    case = dict(N=n,c=list(map(enc,c)),matrix=[list(map(enc,row)) for row in q])
    @cache
    def D(t):
        if not any(t):
            return F(1)
        i = next(i for i, x in enumerate(t) if x)
        h = list(t)
        h[i] -= 1
        ans = c[i]*D(tuple(h))
        for j, count in enumerate(h):
            if count:
                h[j] -= 1
                ans += count*q[i][j]*D(tuple(h))
                h[j] += 1
        return ans
    if flat is not None:
        B = [F(1), F(1)]
        for j in range(2,sum(n)+1):
            B.append(B[-1] + (j-1)*flat*B[-2])
        def D(t):
            return prod(z**k for z,k in zip(c,t))*B[sum(t)]
    total = D(tuple(n))
    d = len(n)
    marks = [()] + [(i,) for i in range(d)] + [(i,j) for i in range(d) for j in range(i,d)]
    for b, order in bits:
        state, y = setup(case,b)
        results = diffuse.evaluate(state,b)
        _, group, M, _, shifts, G, v, t, K, err = state
        assert (K is not None) == (order == 2)
        assert len(results) == len(marks)
        ctx.prec = 256
        zeros = 0
        maxfrac = 0
        for h, result in zip(marks,results):
            rem = list(n)
            ff = 1
            for i in h:
                ff *= rem[i]
                rem[i] -= 1
            if not ff:
                assert result is None
                zeros += 1
                continue
            entry = D(tuple(rem))*ff
            assert result.contains(ball(entry).log())
            if not h:
                continue
            # Check the score independently of common log-value uncertainty.
            target = ball(entry*prod(c[i] for i in h)/(ff*total))/prod(y[group[i]] for i in h)
            approx = arb(1)+sum(t[group[i]] for i in h)
            if len(h)==2:
                g,k = (group[i] for i in h)
                delta = arb(int(g==k))/M[g]
                approx += delta-G[g][k]
                if K is not None:
                    approx += delta*(v[g]+v[k]+delta-G[g][k])-2*K[g][k]
            assert (approx+err).contains(target)
            if err.rad()>0:
                maxfrac = max(maxfrac,float((abs(target-approx)/err.rad()).upper()))
        print(name,"bits",b,"score order",order,"log balls",len(results)-zeros,"exact zeros",zeros,
              "max score error/radius %.7g"%maxfrac)


def malformed_check():
    t = F(1,128)
    row = [enc(0), enc(t)]
    bad = dict(N=[2,2],c=[enc(1),enc(1)],matrix=[row,row])
    value = diffuse.solve(bad,32)[0]
    true = ball(1+3*t+t*t/2).log()
    assert value == 0 and not value.overlaps(true)
    print("Invalid asymmetric input accepted by pack, log",value,"expected for symmetric part",true.str(9))


if __name__ == "__main__":
    assert __debug__ and flint.__version__ == '0.9.0'
    verify_manifests()
    counts = Counter()
    for path in sorted((MATRIX / 'heldout').glob('*.json')):
        case = json.loads(path.read_text())
        state, y = setup(case,race.validate(case,int(path.stem)))
        counts[1+int(state[8] is not None)] += 1
    print("Original cases passed exact rational saddle-defect, grouping, and input-bound checks. Score orders",dict(counts))
    n = [1,2,3,1,2]
    groups = [0,1,0,1,2]
    c = [F(3,4),F(7,5),F(2,3),F(4,3),F(1,2)]
    a = [[3,-2,1],[-2,-1,2],[1,2,1]]
    q = [[c[i]*c[j]*a[g][h]/2**20 for j,h in enumerate(groups)] for i,g in enumerate(groups)]
    exact_checks("mixed",n,c,q,[(20,1),(24,2),(36,2)])
    for sign in (-1,1):
        t = F(sign,4097)
        q = [[x*y*t for x in c[:3]] for y in c[:3]]
        exact_checks("flat %+d"%sign,[1,2,509],c[:3],q,[(3,1),(8,1),(10,2)],flat=t)
    exact_checks("linear",[1,2,3],c[:3],[[F(0)]*3]*3,[(90,1)])
    malformed_check()
