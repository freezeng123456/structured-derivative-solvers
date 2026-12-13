"""Direct exact power expansion for public small toys. No benchmark data."""
from fractions import Fraction as F
from math import factorial, prod
from flint import arb, ctx, fmpq
from reference import solve, _dominant


def pack(N,c,A):
    def pair(q):
        return [q.numerator,q.denominator]
    return dict(N=N, c=list(map(pair,c)),
                matrix=[[pair(c[i]*c[j]*a) for j,a in enumerate(row)]
                        for i,row in enumerate(A)])


def exact(case):
    N = case['N']
    indices = range(len(N))
    def multi(*h):
        return tuple(h.count(i) for i in indices)
    g = {multi(i): F(*case['c'][i]) for i in indices}
    for j in indices:
        for i in range(j+1):
            g[multi(i,j)] = F(*case['matrix'][i][j])/(2 if i == j else 1)
    power = {multi(): F(1)}
    answer = power.copy()
    for t in range(1,sum(N)+1):
        temp = {}
        for u,x in power.items():
            for v,y in g.items():
                w = tuple(a+b for a,b in zip(u,v))
                if all(a<=n for a,n in zip(w,N)):
                    temp[w] = temp.get(w,0)+x*y/t
        for w,x in temp.items():
            answer[w] = answer.get(w,0)+x
        power = temp
    def D(*marker):
        return prod(map(factorial,N))*answer[tuple(n-h for n,h in zip(N,multi(*marker)))]
    return [D()] + [D(i) for i in indices] + [D(i,j) for i in indices for j in indices if i<=j]


def check(name,N,A):
    c = [F(2,3), F(7,11), F(9,2), F(5,3)][:len(N)]
    case = pack(N,c,A)
    truth = exact(case)
    b = 125
    out = solve(case,b)
    ctx.prec = 500
    assert len(out) == len(truth)
    for i,(x,r) in enumerate(zip(out,truth)):
        y = (arb(r.numerator)/r.denominator).log()
        assert x.overlaps(y) and x.rad()<arb((1,-b-25)),(name,i,x,y)
    print(name,len(out),'max radius',float(max(x.rad() for x in out)))


if __name__ == '__main__':
    check('negative diagonal boundary',[12], [[F(-1,384)]])
    check('proportional',[4,2], [[F(-1,192)]*2]*2)
    check('no interactions',[3,2,2], [[0]*3]*3)
    check('mixed signs, zero anchor diagonal',[2,2,2],
          [[0,F(1,193),F(-2,401)],[F(1,193),F(-1,250),0],[F(-2,401),0,F(2,423)]])
    check('sparse signed',[2,3,2,3],
          [[F(u,900) for u in row] for row in
           [[2,-1,-1,1],[-1,0,2,0],[-1,2,-1,2],[1,0,2,0]]])
    check('grouped nonadjacent coordinates',[2,3,2,3],
          [[F(u,900) for u in row] for row in
           [[2,-1,-1,-1],[-1,0,2,0],[-1,2,-1,2],[-1,0,2,0]]])
    check('dense signed',[3,2,3,4],
          [[F((-1)**(i*j+i+j),401+17*(i+j)+3*i*j) for j in range(4)] for i in range(4)])
    ctx.prec = 420
    n = 1 << 170
    for sign in (1,-1):
        a = fmpq(sign,32*n)
        x,y,z = (_dominant(n-i,a,205) for i in range(3))
        r = (x-y).exp()-1-(n-1)*arb(a)*(z-y).exp()
        assert r.contains(0) and r.rad()<arb((1,-195)),r
        print('scalar recurrence, sign',sign,'residual radius',float(r.rad()))
