"""Input checks for use outside the frozen race. Runs the unmodified solver."""
from fractions import Fraction
if __package__:
    from . import diffuse
else:
    import diffuse

def solve(case,b):
    n,c,Q=(case[k] for k in ('N','c','matrix'))
    d=len(n)
    if not d or len(c)!=d or len(Q)!=d or any(len(row)!=d for row in Q):
        raise ValueError('inconsistent dimensions')
    if type(b)!=int or b<=0 or any(type(x)!=int or x<=0 for x in n):
        raise ValueError('positive integer precision and orders required')
    def rational(pair):
        if len(pair)!=2 or any(type(x)!=int for x in pair) or pair[1]==0:
            raise ValueError('expect rational pairs with nonzero denominator')
        return Fraction(*pair)
    if any(rational(x)<=0 for x in c):raise ValueError('positive linear terms required')
    for i,row in enumerate(Q):
        rational(row[i])
        for j in range(i):
            if rational(row[j])!=rational(Q[j][i]):
                raise ValueError('matrix must be symmetric before grouping')
    return diffuse.solve(case,b)
