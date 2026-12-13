"""Independent private reference for the six saddle stress cases, python-flint.

Run python3 -B independent.py from this directory.  The logarithm is lifted from w=0.
No Gaussian or determinant correction is used, even in the tail estimate.

Let u=-w, a=(p,1), M=N-b1, L=N-b2, with b the coefficient marker
or (0,0). After division by the marker prefactor (N)_{b1}(N)_{b2},
the answer is W_{M,L}(u) = sum_h (-u)^h (M)_{ph} (L)_h/h!,
where (m)_k denotes a falling factorial. With T=u(M+pT)^p(L+T),
S=pT-M log(1+pT/M)-L log(1+T/L) has u S'(u)=-T.
Use exact factorial-scaled log coefficients and Lagrange inversion
for S. The subtraction is in Z before any floating-point operations.

Independent uniform bound for h>K
---------------------------------
For P=W_{m-1,l}/W_{m,l}, Q=W_{m,l-1}/W_{m,l}, subscripts (m,l),
direct deletion of one labeled vertex gives
 P_{m,l} = 1/(1-pu(m-1)_{p-1} l P_{m-1,l}^{p-1} Q_{m-p,l}),
 Q_{m,l} = 1/(1-u(m)_p P_{m,l-1} P_{m-1,l-1}^{p-1}).
Terms with too few vertices in the denominator expansion are omitted.
Also -u(log W_{M,L})' = u(M)_p L P_{M,L} P_{M-1,L}^{p-1} Q_{M-p,L}.
Freezing every count factor at M,L (including those inside the falling
factorials) majorizes this nonnegative series, by geometric expansion.
The two frozen ratios are 1+pT/M and 1+T/L, so the last expression
becomes T. At degree h, each expanded term contains <=3h count factors
with losses of at most 3h per factor relative to M,L, since a path
uses at most h edges of size <=3. Thus the relative loss of a term
is <=9h^2/min(M,L) by 1-prod(1-d_i)<=sum d_i. If this bound exceeds
one it holds trivially, also for omitted terms. Consequently
 0 <= [u^h](log W-S) <= 9h [u^h]T/min(M,L).

For |u| <= rho=4|w|, rho N^p < 9/256. The map for T/N sends the
disk |T/N|<=1/8 strictly inside itself, since (9/256)(5/4)^3 < 1/8.
Iteration majorizes the formal series with T(rho)<=N/8. Hence the
branch exists and the convergent log series exponentiates to W on
the disk by the formal identity. At the actual u the correction
tail is bounded by 9(K+1)4^(-K-1) T(rho)/min(M,L)
<=9(K+1)4^(-K-1)/4 < 2^-214, K=110, min(M,L)>=N/2.

At the actual u the map for T/N has Lipschitz constant bounded by
(sqrt(5)/256)(p^2+1)(5/4)^2 < 1/8 on that disk. Thus starting at
zero, j interval iterations followed by padding of 2^(-3j-3)
enclose T/N. The logarithm arguments lie in the right half-plane.
"""
from math import comb
import json
from pathlib import Path

from flint import acb, arb, ctx, fmpz

K = 110
TAIL_BITS = 214
assert 9 * (K + 1) * 2**TAIL_BITS < 4**(K + 2)


def falling(n, k):
    value = fmpz(1)
    for i in range(k):
        value *= n - i
    return value


def pad(z, bits):
    error = arb(0, (1, -bits))
    return z + acb(error, error)


def leading(N, M, L, p):
    t = acb(1, -2)/256  # u N^p, unchanged at shifted targets
    m = arb(M)/N
    l = arb(L)/N
    y = acb(0)
    steps = (ctx.prec - 32)//3
    for _ in range(steps):
        y = t * (m+p*y)**p * (l+y)
    T = N * pad(y, 3*steps+3)
    r1 = 1 + p*T/M
    r2 = 1 + T/L
    assert r1.real > 0 and r2.real > 0
    return p*T - M*r1.log() - L*r2.log()


def correction_coefficients(M, L, p):
    """Return pairs (numerator, denominator) for degrees 1 through K."""
    M = fmpz(M)
    L = fmpz(L)
    moments = [fmpz(1)]
    cumulants = [fmpz(0)]
    fac = fmpz(1)
    # C_h=[t^(h-1)](M+p*t)^(ph)(L+t)^h
    #    =M^((p-1)h+1)*L*sum_j binom(ph,j)binom(h,j+1)(pL)^j M^(h-1-j)
    powers = [fmpz(1)]
    for h in range(1, K+1):
        fac *= h
        powers.append(powers[-1] * (p*L))
        moment = moments[-1] * falling(M-p*(h-1), p) * (L-h+1)
        moments.append(moment)
        kappa = moment
        for j in range(1, h):
            kappa -= comb(h-1, j-1) * cumulants[j] * moments[h-j]
        cumulants.append(kappa)
        C = fmpz(0)
        for j in range(h):
            C = C*M + (comb(p*h,j)*comb(h,j+1))*powers[j]
        C *= M**((p-1)*h+1) * L
        num = (-1)**h * h*h * kappa + fac*C
        assert num >= 0
        yield num, fac*h*h


def evaluate(bits, p, b):
    N = 1 << bits
    M = N-b[0]
    L = N-b[1]
    assert p in (1, 2) and min(M,L) >= N//2 and N >= 4
    u = acb(1, -2) / (256*N**p)
    prefactor = falling(N,b[0]) * falling(N,b[1])
    s = leading(N,M,L,p)
    correction = acb(0)
    for num, den in reversed(list(correction_coefficients(M,L,p))):
        correction = u * (correction + arb(num)/den)
    ans = arb(prefactor).log() + s + correction
    assert ans.rad() < arb((1,-245))
    return pad(ans, TAIL_BITS)


def cases():
    for bits in (40,128,512):
        ctx.prec = bits + 320
        for p in (1,2):
            for slot, b in [('value',(0,0)),('c1',(1,0)),('c2',(0,1)),('w',(p,1))]:
                z = evaluate(bits,p,b)
                re = z.real.str(more=True)
                im = z.imag.str(more=True)
                parsed = acb(arb(re),arb(im))
                assert parsed.contains(z)
                assert parsed.rad() < arb((1,-210))
                yield dict(bits=bits,a=[p,1],slot=slot,re=re,im=im)


def selftest():
    """Direct small finite sums, including terms past the last nonzero moment."""
    ctx.prec = 400
    for bits in (3,6):
        N = 1 << bits
        for p in (1,2):
            w = acb(-1,2)/(256*N**p)
            for b in [(0,0),(1,0),(0,1),(p,1)]:
                direct = acb(0)
                factor = acb(1)
                for h in range(N+1):
                    direct += falling(N,b[0]+p*h)*falling(N,b[1]+h)*factor
                    factor *= w/(h+1)
                assert direct.real > 0
                z = evaluate(bits,p,b)
                assert z.contains(direct.log())


def check_gradients(rows):
    """Check N F = d_{c_i} F + a_i w d_w F for both coordinates."""
    ctx.prec = 1024
    groups = {}
    for row in rows:
        z = acb(arb(row['re']),arb(row['im']))
        assert z.rad() < arb((1,-210))
        groups.setdefault((row['bits'],row['a'][0]),{})[row['slot']] = z
    assert len(groups) == 6
    for (bits,p), logs in groups.items():
        N = 1 << bits
        w = acb(-1,2)/(256*N**p)
        ratios = {k:(v-logs['value']).exp()/N for k,v in logs.items()}
        for slot, degree in [('c1',p),('c2',1)]:
            residual = ratios[slot] + degree*w*ratios['w'] - 1
            assert residual.contains(0) and residual.abs_upper() < arb((1,-200))
        if p == 1:
            assert logs['c1'].overlaps(logs['c2'])


if __name__ == '__main__':
    selftest()
    rows = list(cases())
    check_gradients(rows)
    output = Path(__file__).with_name("independent.jsonl")
    with output.open('w',encoding='utf-8') as f:
        for row in rows:
            print(json.dumps(row,separators=(',',':')),file=f,flush=True)
