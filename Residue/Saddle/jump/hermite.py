"""Certified short Hermite expansion for the balanced jump class in Hermite.md.

For a valid input, return natural logs of the value and all ordinary
coefficient derivatives, ordered c, q, w.  Requires python-flint 0.9.0.
"""
from flint import arb, ctx


def solve(case, b):
    N = case['N']
    A = case['a']
    E = min(N).bit_length()-1
    if not (72 <= E <= 120 and E % 2 == 0 and b <= E+20):
        raise ValueError("outside Hermite certificate")
    ctx.prec = E+b+44
    C, Q, W = ([arb(p)/r for p, r in case[k]] for k in ('c','q','w'))
    # Hermite log at the centered c0 = n-2q.  Insert c-c0 to first order.
    base = arb(0)
    inv = []
    shifts = []
    first = []
    second = []
    for n, c, q in zip(N, C, Q):
        n = arb(n)
        x = 1/(n+2*q)
        g = 2*q*x
        B = 1+2*g
        C2 = 2*g*(1-2*g)
        u = n-2*q-c
        base += n*n.log()-q-u-(2*q/n).log1p()/2+g*g*(10*g-9)/(12*n)
        inv.append(x)
        # Quartic log(H_{n-s}/H_n) shared across all long gradients.
        xx = x*x
        BB = B*B
        l = (u+B/2)*x
        t = -x/2+(BB-C2)*xx/4
        v = -B*xx/6
        z = (C2-2*BB)*xx*x/24
        shifts.append((l,t,v,z))
        first.append(l+t+v+z)
        second.append(2*l+4*t+8*v+16*z)

    # Include one weighted interaction.  Leading Gaussian overlap suffices
    # for this term even on the gradient with the same large jump.
    normed = [[x*a for x,a in zip(inv,row)] for row in A]
    def dot(a, y):
        return sum((v*r for v,r in zip(a,y) if v), start=arb(0))
    rare = [w*(-dot(a,y)/2).exp() for w,a,y in zip(W,A,normed)]
    common = base+sum(rare)
    long = []
    for j, a in enumerate(A):
        shift = sum((s*(l+s*(t+s*(v+s*z))) for s,(l,t,v,z) in zip(a,shifts) if s),
                    start=arb(0))
        long.append(base+shift)
        for k in range(j+1):
            overlap = (-dot(a,normed[k])).exp()
            long[j] += rare[k]*overlap
            if k != j:
                long[k] += rare[j]*overlap

    # Uniform analytic radius 128 M^(-3/2).  Arb includes numerical error.
    error = arb(0,(1,7-3*(E//2)))
    out = [common+error]
    out.extend(common+s+error for s in first)
    out.extend(common+s+error for s in second)
    out.extend(y+error for y in long)
    tol = arb((1,-b-4))
    if not all(y.rad() <= tol for y in out):
        raise ArithmeticError("insufficient log precision")
    return out
