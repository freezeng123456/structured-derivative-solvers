"""Exact checks of derivation counts only. No approximation or Barvinok code."""
from collections import Counter
from fractions import Fraction
from math import factorial as fac, prod
from itertools import product, permutations

def compositions(N, m):
    if m == 1:
        yield (N,)
        return
    for i in range(N+1):
        for rest in compositions(N-i, m-1):
            yield (i,) + rest

def determinant(a):
    return sum((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
               * prod(a[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(a))))

def direct(d, labels, steps, start):
    counts = Counter()
    edges = d*d*labels
    for seq in product(range(d*labels), repeat=steps):
        i = start
        c = [0]*edges
        for coin in seq:
            c[i*d*labels + coin] += 1
            i = coin // labels
        counts[i,tuple(c)] += 1
    return counts

def profiles(d, labels, steps, start):
    counts = Counter()
    disconnected = 0
    for c in compositions(steps,d*d*labels):
        K = [[sum(c[(i*d+j)*labels:(i*d+j+1)*labels]) for j in range(d)]
             for i in range(d)]
        n = [int(i == start) + sum(row[i] for row in K) for i in range(d)]
        stop = [n[i]-sum(K[i]) for i in range(d)]
        if min(stop)<0: continue
        assert sum(stop) == 1
        end = stop.index(1)
        active = [i for i in range(d) if n[i]]
        D = determinant([[int(i==j)*n[i]-K[i][j] for j in active] for i in active])
        w, rem = divmod(D * prod(fac(n[i]-1) for i in active), prod(map(fac,c)))
        assert w >= 0 and rem == 0
        if w:
            counts[end,c] = w
        else:
            disconnected += 1
    return counts,disconnected

def aggregate(d, labels, walks, weight, orders):
    sums = Counter()
    for (t,c),mult in walks.items():
        e = [0]*(d*d + d*labels)
        hist = [0]*labels
        for j,k in enumerate(c):
            pair,label = divmod(j,labels)
            e[pair] += k
            e[d*d + (pair%d)*labels+label] += k
            hist[label] += k
        for order in orders:
            term = mult
            for h,w,m in zip(e,weight,order):
                term *= 0 if h<m else (fac(h)//fac(h-m))*w**(h-m)
            sums[t,tuple(hist),order] += term
    return sums

def derivative_recurrence(d,labels,start,N,weight,orders):
    """Direct product rule on endpoint/histogram probabilities."""
    closed = {r for q in orders for r in product(*(range(x+1) for x in q))}
    descend = {(r,i): tuple(h-(i==j) for j,h in enumerate(r))
               for r in closed for i,n in enumerate(r) if n}
    def multiply(row,i):
        return {r: weight[i]*row[r] + (r[i]*row[descend[r,i]] if r[i] else 0)
                for r in closed}
    current = {(start,(0,)*labels):{r:int(not any(r)) for r in closed}}
    for _ in range(N):
        following = {}
        for (i,hist),row in current.items():
            for j in range(d):
                after_transition = multiply(row,i*d+j)
                for label in range(labels):
                    after_emission = multiply(after_transition,d*d+j*labels+label)
                    key = j,tuple(x+(a==label) for a,x in enumerate(hist))
                    target = following.setdefault(key,Counter())
                    target.update(after_emission)
        current = following
    return {(i,h,r):row[r] for (i,h),row in current.items() for r in orders}

def chain():
    cases = profiles_count = paths = rejected = partials = zero_derivatives = 0
    for d, top in ((2,6),(3,4)):
        labels = 2
        for start in range(d):
            for N in range(top+1):
                ref = direct(d,labels,N,start)
                got,reject = profiles(d,labels,N,start)
                assert ref == got, (d,start,N,got-ref,ref-got)
                cases += 1
                rejected += reject
                profiles_count += len(ref)
                paths += sum(ref.values())
                m = d*d+d*labels
                weights = tuple((3*j)%7 for j in range(m))
                orders = [tuple(int(i==j) for i in range(m)) for j in range(m)]
                orders += [tuple(0 for _ in weights),tuple(2*int(i==0)+int(i==d*d) for i in range(m))]
                test = aggregate(d,labels,got,weights,orders)
                assert dict(test) == derivative_recurrence(d,labels,start,N,weights,orders)
                partials += len(test)
                zero_derivatives += sum(x>0 and any(m and not w for m,w in zip(order,weights))
                                        for (t,h,order),x in test.items())
    print("walk lengths/start cases, direct walks, positive profiles, rejected disconnected profiles,",
          "aggregate values and partials, nonzero partials at zero entries")
    print(cases, paths, profiles_count, rejected, partials, zero_derivatives)
    assert rejected > 0 and zero_derivatives > 0

def silent():
    # Y=1+(3/16)Y^2+xY.  The constant branch is 4/3, J=1/2, T=2.
    # Direct square-root formula against properized slot profiles via scalar inversion.
    top = 24
    radical = [Fraction(1,2)]
    direct_y = [Fraction(4,3)]
    for n in range(1,top+1):
        radical.append(Fraction({1:-2,2:1}.get(n,0)) -
                        sum(radical[i]*radical[n-i] for i in range(1,n)))
        direct_y.append(Fraction(8,3)*(-int(n==1)-radical[n]))
    ref = [1]+[0]*top
    tests = 0
    for g in range(1,7):
        ref = [sum(ref[k]*direct_y[n-k] for k in range(n+1)) for n in range(top+1)]
        for n in range(top+1):
            # Y=u+Z, Z=(3/8)Z^2+(8/3)x+2xZ.
            total = Fraction(4,3)**g if n==0 else 0
            for r in range(1,g+1):
                wrapper = Fraction(fac(g),fac(r)*fac(g-r))*Fraction(4,3)**(g-r)
                for leaves in range(r,n+1):
                    forks = leaves-r
                    unary = n-leaves
                    m = forks+leaves+unary
                    trees = Fraction(r*fac(m-1),fac(forks)*fac(leaves)*fac(unary))
                    total += wrapper*trees*Fraction(3,8)**forks*Fraction(8,3)**leaves*2**unary
            assert total == ref[n], (n,g,total,ref[n])
            tests += 1
    print("exact scalar silent-branch power coefficients",tests)

if __name__ == "__main__":
    chain()
    silent()
