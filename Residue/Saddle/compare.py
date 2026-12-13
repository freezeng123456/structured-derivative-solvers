"""Test containment of independent complex intervals in the large multiplicity intervals."""
from flint import acb,arb,ctx
import json
ctx.prec=1200
oracle={(r['bits'],tuple(r['a']),r['slot']):acb(arb(r['re']),arb(r['im'])) for r in map(json.loads,open('independent.jsonl'))}
assert len(oracle)==24
for row in map(json.loads,open('runs.jsonl')):
    e=row['e'];a=tuple(row['a'])
    worst=arb(0)
    for key,pair in zip(('value','c1','c2','w'),row['logs']):
        a1=acb(arb(pair[0]),arb(pair[1]))
        ref=oracle.pop((e,a,key))
        assert a1.contains(ref), (e,a,key,a1-ref,a1.rad(),ref.rad())
        worst=max(worst,abs(a1.mid()-ref.mid())/a1.rad())
        assert a1.rad()<arb(2)**(-82)
    print(e,a,row['orders'],'all 4 enclosed, max midpoint displacement / radius',float(worst))
assert not oracle
