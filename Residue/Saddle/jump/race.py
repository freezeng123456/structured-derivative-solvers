"""Frozen protocol. Run python3 -B race.py from this folder. Output JSONL to stdout."""
import sys,os,json,time,subprocess,statistics,resource,hashlib
from pathlib import Path
from fractions import Fraction as Q

METHODS=['phase','hermite','taylor']
def validate(c):
    n=c['N'];d=len(n);e=min(n).bit_length()-1;m=2**e
    assert all(type(x) is int and m<=x<=5*m//4 for x in n)
    a=c['a'];r=len(a)
    assert 2<=d<=6 and 1<=r<=3 and 72<=e<=120 and e%2==0
    assert all(len(t)==d and all(type(y) is int and y>=0 for y in t)
        and sum(y>0 for y in t)>=2 and 2**(e//2-1)<=sum(t)<=2**(e//2+1) for t in a)
    assert len(set(map(tuple,a)))==r
    lin,q,w=([Q(p,v) for p,v in c[key]] for key in ['c','q','w'])
    assert len(lin)==d and len(q)==d and len(w)==r
    assert all(Q(v,128)<=abs(y)<=Q(v,32) for v,y in zip(n,q))
    assert all(0<abs(x)<=Q(1,64*m) for x in w)
    assert all(v==l+2*y+sum(z*t[i] for z,t in zip(w,a)) for i,(l,y,v) in enumerate(zip(lin,q,n)))
    return e+20

def single(method,filename):
    from importlib import import_module
    from flint import ctx
    mod=import_module(method)
    case=json.loads(Path(filename).read_text())
    b=validate(case)
    def one():
        t=time.perf_counter_ns()
        if method=='phase':
            prep=mod.setup(case,b)
            mid=time.perf_counter_ns()
            z=mod.evaluate(prep)
        else:
            mid=t
            z=mod.solve(case,b)
        end=time.perf_counter_ns()
        assert len(z)==1+2*len(case['N'])+len(case['a'])
        return z,(mid-t,end-mid,end-t)
    z,first=one()
    warm=[]
    if method!='reference':
        for i in range(3):
            q,t=one()
            assert all(x.overlaps(y) for x,y in zip(z,q))
            warm.append(t)
    peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform!='darwin':peak*=1024
    print(json.dumps(dict(first=first,warm=warm,peak_bytes=peak,prec=ctx.prec,
        logs=[x.str(ctx.prec,more=True) for x in z])))

def collect(m,f):
    return json.loads(subprocess.check_output([sys.executable,'-B',__file__,m,str(f)]))

def checked(round_id,f,m,b,row,ref):
    from flint import arb,ctx
    ctx.prec=1600
    z=[arb(x) for x in row['logs']];r=[arb(x) for x in ref['logs']]
    rad=max(x.rad() for x in z)
    error=max(abs(x.mid()-y.mid())+y.rad() for x,y in zip(z,r))
    valid=(rad<arb(2)**(-b-2) and error<arb(2)**(-b-2) and all(x.overlaps(y) for x,y in zip(z,r)))
    print(json.dumps(dict(case=f.stem,round=round_id,method=m,b=b,passed=bool(valid),
        rad=float(rad),err=float(error),**row)),flush=True)

def race():
    for line in Path('FROZEN.sha256').read_text().splitlines():
        digest,name=line.split()
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==digest
    cases=sorted(Path('heldout').glob('*.json'))
    assert len(cases)==9
    ref={}
    for f in cases:
        ref[f]=collect('reference',f)
        b=validate(json.loads(f.read_text()))
        checked(-1,f,'reference',b,ref[f],ref[f])
    for r in range(3):
        for j,f in enumerate(cases):
            b=validate(json.loads(f.read_text()))
            k=(r+j)%3
            for m in METHODS[k:]+METHODS[:k]:
                try:checked(r,f,m,b,collect(m,f),ref[f])
                except Exception as e:
                    print(json.dumps(dict(case=f.stem,round=r,method=m,b=b,passed=False,exception=str(e))),flush=True)

if __name__=='__main__':
    if len(sys.argv)>1:single(*sys.argv[1:])
    else: race()

