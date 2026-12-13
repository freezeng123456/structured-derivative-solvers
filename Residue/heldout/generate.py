"""Private deterministic inputs. Only uses constraints from ../Protocol.md."""
import hashlib
import random
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FREEZE = '41f8153aa9932c452289eaa0e06b281e5369836873556563ce0de8a3fffce8ad'
SEED = 0x8ac31b765f902dd7
Q = 1 << 20
rng = random.Random(SEED)
# n, inclusive sampling window, Markov, singleton range, parity
spec = [
    (3, 16, 32, True, 'regular', 0),
    (4, 47, 94, False, 'tiny', 1),
    (6, 69, 135, True, 'weak', 0),
    (5, 96, 192, False, 'regular', 1),
    (5, 16384, 32768, True, 'tiny', 1),
    (6, 23101, 46202, False, 'regular', 0),
    (3, 34817, 69634, True, 'regular', 1),
    (4, 49152, 98304, False, 'weak', 0),
    (5, 65536, 131072, True, 'weak', 1),
    (4, 335000, 670000, True, 'tiny', 1),
    (5, 798423, 1596846, False, 'regular', 1),
    (3, 1290000, 2580000, True, 'regular', 0),
    (5, 4194304, 8388608, True, 'weak', 0),
    (4, 16777216, 33554432, False, 'tiny', 1),
]
EXTRA = 'case10'
BOUNDS = {'regular': (Q//4, 2*Q), 'weak': (16, 16384), 'tiny': (16, 128)}

def decimal(z):
    return f'{z//Q}.{(z%Q)*5**20:020d}'.rstrip('0').rstrip('.')

def make(i, options):
    n, lo, hi, markov, mode, parity = options
    while True:
        a = rng.sample(range(lo,hi+1),n)
        if sum(a)%2 == parity and (i>4 or sum(a)<=750):
            break
    b = [rng.randint(*BOUNDS[mode]) for _ in a]
    while True:
        rows = [(rng.randint(576717,1258291),rng.randint(576717,1258291),
                 rng.randint(3*Q//2,7*Q//2)) for _ in a]
        if i==4: # substantial spread in regular b, d, u and v
            b[0], b[-1] = Q//4, 2*Q
            rows[1] = (1258291,576717,3*Q//2)
            rows[2] = (576717,1258291,7*Q//2)
        def ratio(row):
            return F(row[1],row[0])
        if markov:
            rows.sort(key=ratio,reverse=True)
            if any(10*d*Q<=11*u*v for u,v,d in rows):
                continue
            if any(ratio(x)-ratio(y)<F(1,25) for x,y in zip(rows,rows[1:])):
                continue
        elif ratio(rows[1])>=ratio(rows[2]):
            continue
        break
    u,v,d = zip(*rows)
    lines = [str(n),' '.join(map(str,a))]
    lines.extend(' '.join(map(decimal,w)) for w in (b,d,u,v))
    return '\n'.join(lines)+'\n'

def validate(cases,extra):
    assert list(cases)==[f'case{i:02}' for i in range(1,15)]
    bins = [[],[],[]]
    large_mins = []
    for i,(name,data) in enumerate(cases.items(),1):
        ns,al,*body = data.splitlines()
        group = 0 if i<=4 else 1 if i<=9 else 2
        n = int(ns)
        assert 3<=n<= (5 if group==2 else 6)
        a = list(map(int,al.split()))
        assert len(a)==len(set(a))==n and max(a)<=2*min(a)
        low,high = [(16,192),(16384,131072),(262144,33554432)][group]
        assert low<=min(a)<=max(a)<=high
        if group==0:
            assert sum(a)<=750
        if group==2:
            large_mins.append(min(a))
        b,d,u,v = rows = [[F(x) for x in line.split()] for line in body]
        assert all(len(w)==n for w in rows)
        assert all(x>0 and Q%x.denominator==0 and F(float(x))==x for w in rows for x in w)
        weak = all(F(1,65536)<=x<=F(1,64) for x in b)
        tiny = max(b)<=F(1,8192)
        assert weak or all(F(1,4)<=x<=2 for x in b)
        assert all(F(3,2)<=x<=F(7,2) for x in d)
        assert all(F(11,20)<=x<=F(6,5) for x in u+v)
        r = [y/x for x,y in zip(u,v)]
        gaps = [x-y for x,y in zip(r,r[1:])]
        markov = min(gaps)>=F(1,25) and all(10*z>11*x*y for x,y,z in zip(u,v,d))
        assert markov or min(gaps)<0
        if i==4:
            assert max(b)/min(b)>=8 and all(max(w)/min(w)>2 for w in [d,u,v])
        if name==extra:
            assert group==2 and markov and max(a)<=1048576
        bins[group].append((markov,weak,sum(a)%2,tiny))
    assert extra in cases and sum(x>=4194304 for x in large_mins)>=2 and max(large_mins)>=16777216
    for batch in bins:
        assert 2<=sum(m for m,w,o,t in batch)<len(batch)
        assert any(w and o for m,w,o,t in batch)
    assert any(w and not o for batch in bins for m,w,o,t in batch)
    assert any(t for batch in bins for m,w,o,t in batch)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def write_once(path,data):
    if path.exists():
        if path.read_bytes()!=data:
            raise RuntimeError(f'Refusing to replace {path}')
    else:
        path.write_bytes(data)

if __name__=='__main__':
    if not __debug__ or sha((ROOT.parent/'Protocol.md').read_bytes())!=FREEZE:
        raise RuntimeError('Requires enabled assertions and frozen protocol')
    cases = {f'case{i:02}':make(i,s) for i,s in enumerate(spec,1)}
    validate(cases,EXTRA)
    for name,data in [*cases.items(),('hermite_extra',EXTRA+'\n')]:
        write_once(ROOT/(name+'.txt'),data.encode('ascii'))
    disk = {k:(ROOT/(k+'.txt')).read_text() for k in cases}
    validate(disk,(ROOT/'hermite_extra.txt').read_text().strip())
    notes = f"""# Private held-out inputs

Generated with CPython 3.9.6 and seed `{SEED:#x}` after freezing Protocol.md at SHA-256 `{FREEZE}`. Run `python3 generate.py` to reproduce or verify. The generator refuses to replace changed files. No solver, reference or timing was used.

The design fixes the dimension, repeat window, class, singleton range and parity before sampling. Distinct repeats are sampled uniformly without replacement subject to parity and the small total-order limit. Parameters use a grid with spacing 2⁻²⁰. Markov tuples are sorted by ratio and filtered for both inequalities. Each non-Markov case has a rise between interior coordinates 2 and 3. Case04 fixes extremes for an eightfold singleton spread and more than twofold spread in every other parameter family. Tiny means all singletons are at most 2⁻¹³. Case10 is the extra Hermite case.

The checks use exact rational arithmetic on the serialized decimals, test exact binary64 representation and verify all group constraints.

| Case | n | Min | Max | Total | Markov | Singletons |
|---|---:|---:|---:|---:|---|---|
"""
    for (k,data),(_,_,_,m,s,_) in zip(disk.items(),spec):
        a = list(map(int,data.splitlines()[1].split()))
        notes += f"| {k} | {len(a)} | {min(a)} | {max(a)} | {sum(a)} | {'yes' if m else 'no'} | {s} |\n"
    notes += '\n## SHA-256\n\n```\n'
    for fn in ['generate.py',*[k+'.txt' for k in cases],'hermite_extra.txt']:
        notes += f"{sha((ROOT/fn).read_bytes())}  {fn}\n"
    write_once(ROOT/'Generation.md',(notes+'```\n').encode())
    print('Validated all 14 cases in memory and from disk.')
