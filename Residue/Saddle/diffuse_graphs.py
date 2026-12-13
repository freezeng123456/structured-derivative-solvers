"""Enumerate connected Wick contractions in DiffuseCrit.md by degree."""
from collections import Counter
from itertools import permutations
from fractions import Fraction as F
from math import prod, factorial

def pairs(l):
    if not l:
        yield ()
        return
    for j in range(1,len(l)):
        for p in pairs(l[1:j]+l[j+1:]):
            yield ((l[0],l[j]),)+p

def diagrams(degrees):
    n = len(degrees)
    V=range(n)
    perms=[p for p in permutations(V) if tuple(degrees[j] for j in p)==degrees]
    legs=tuple(i for i,deg in enumerate(degrees) for _ in range(deg))
    graph=Counter()
    for P in pairs(legs):
        seen={0}
        for _ in V:
            for i,j in P:
                if i in seen or j in seen: seen.update((i,j))
        if len(seen)!=n: continue
        label=min(tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in P)) for p in perms)
        graph[label]+=1
    weight=F(1,prod(degrees)*len(perms))
    print(degrees, "overall", weight*sum(graph.values()))
    for P,num in sorted(graph.items()):
        print("  ",num*weight, " ".join("ijkl"[i]+"ijkl"[j] for i,j in P))

for degree in ((4,),(3,3),(6,),(5,3),(4,4),(4,3,3),(3,3,3,3)):
    diagrams(degree)
