"""Rational cross-check for connected gradients and K4 estimates. See DiffuseCrit.md."""
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path

def verify(N,r,A,inv):
    I = range(len(N))
    K = [[(inv[i][j]*r[j]/r[i]-(i==j))/N[j] for j in I] for i in I]
    assert all(K[i][j]==K[j][i] for i,j in product(I,repeat=2))
    B = [[(i==j)*sum(K[i][k]*N[k] for k in I)/N[i]-K[i][j] for j in I] for i in I]
    diag = [B[i][i]+K[i][i] for i in I]
    def contraction(i,j):
        v=[N[k]*K[i][k]*K[j][k] for k in I]
        T=sum(v[k]*K[k][l]*v[l] for k,l in product(I,repeat=2))
        U=sum(diag[k]*v[k]**2 for k in I)
        J=sorted({i,j})
        if len(J)==1:
            J.append(next(k for k in I if k!=i))
        a,b=J
        x,y=[sum(B[k][l]*v[l] for l in I) for k in J]
        det=B[a][a]*B[b][b]-B[a][b]**2
        assert det>0 # connected examples
        D=U-(x*x*B[b][b]+y*y*B[a][a]-2*x*y*B[a][b])/det
        assert T <= D <= U
        if len(N)==3: assert T==D
        simple = sum(N[h]*N[l]*K[h][l]*K[i][h]**2*K[j][l]**2 for h,l in product(I,repeat=2))
        assert T<=simple
        return T, D, simple
    T = [[contraction(i,j) for j in I] for i in I]
    path=Path(__file__).with_name('diffuse_graphs.log')
    grad=[[[F(0) for j in I] for i in I] for p in range(4)]
    k4 = [[F(0) for j in I] for i in I]
    Bstar = [[F(0) for j in I] for i in I]
    loops = [F(0) for i in I]
    for line in path.read_text().splitlines():
        if line.startswith("("):
            continue
        weight, *edges = line.split()
        edges = [tuple('ijkl'.index(k) for k in edge) for edge in edges]
        n = max(max(e) for e in edges)+1
        p = len(edges)-n+1
        for m in product(I,repeat=n):
            w = F(weight)*prod(N[i] for i in m)
            mapped=[(m[i],m[j]) for i,j in edges]
            for pos,(i,j) in enumerate(mapped):
                t=w*prod(K[a][b] for idx,(a,b) in enumerate(mapped) if pos!=idx)/2
                grad[p][i][j]+=t
                grad[p][j][i]+=t
                if p==3 and edges[pos][0]==edges[pos][1]: loops[i]+=2*t
                if n==4 and len(set(edges))==4 and all(h!=l for h,l in edges):
                    Bstar[i][j]+=t
                    Bstar[j][i]+=t
                if n==4 and len(set(edges))==6 and all(h!=l for h,l in edges):
                    k4[i][j]+=t
                    k4[j][i]+=t
    for i,j in product(I,repeat=2):
        assert k4[i][j]==4*N[i]*N[j]*T[i][j][0]
        assert Bstar[i][j]>=2*N[i]*N[j]*T[i][j][2]
    def dgrad(i,j):
        da=[[F((a==i)*(b==j)+(a==j)*(b==i),N[i]*N[j]) for b in I] for a in I]
        dr=[sum(inv[a][b]*r[b]**2*sum(da[b][k]*N[k]*r[k] for k in I) for b in I) for a in I]
        dc=[[da[a][b]*r[a]*r[b]+A[a][b]*(dr[a]*r[b]+r[a]*dr[b]) for b in I] for a in I]
        M=[[(a==b)+K[a][b]*N[b] for b in I] for a in I]
        dk=[[sum(M[a][h]*dc[h][l]*M[b][l] for h,l in product(I,repeat=2))
             for b in I] for a in I]
        values = [sum(((a==b)+N[a]*K[a][b])*N[b]*dc[b][a]
                      for a,b in product(I,repeat=2))/2]  # dL1
        for p in (2,3):
            values.append(sum(grad[p][a][b]*dk[a][b] for a,b in product(I,repeat=2)))
        excess=sum(4*N[a]*N[b]*(T[a][b][1]-T[a][b][0])*dk[a][b] for a,b in product(I,repeat=2))
        assert excess >= 0
        simple_excess=sum(4*N[a]*N[b]*(T[a][b][2]-T[a][b][0])*dk[a][b] for a,b in product(I,repeat=2))
        direct = 2*r[i]**2*loops[i]/N[i]**2 if i==j else F(0)
        assert 0<=simple_excess <= 2*(values[2]-direct)
        return values, excess, direct
    return [[dgrad(i,j) for j in I] for i in I]
