"""Frozen protocol. Run python3 -B race.py from this folder. Output JSONL to stdout."""
import sys,os,json,time,subprocess,statistics,resource,hashlib
from pathlib import Path
from fractions import Fraction as Q

METHODS=['diffuse','control.hermite','taylor']
def validate(c,idx):
    from flint import fmpq_mat,fmpq
    N=c['N'];d=len(N);n=sum(N);E=n.bit_length()-1
    assert 82<=E<=164 and d==[2,4,7,2,4,7,4,10,16][idx-1]
    assert min(N)>=2 and all(type(x)==int for x in N)
    C=[Q(*x) for x in c['c']]
    assert len(C)==d and all(Q(1,3)<=a<=3 for a in C)
    A=[[Q(*x)/C[i]/C[j] for j,x in enumerate(row)] for i,row in enumerate(c['matrix'])]
    assert len(A)==d and A==list(map(list,zip(*A)))
    vals=set(x for row in A for x in row)
    assert 0 not in vals and Q(1,64)<=n*max(map(abs,vals))<=Q(1,32)
    if idx<=6:
        assert min(vals)<0<max(vals) and max(sorted(N)[:-1])<=4
        assert fmpq_mat([[fmpq(x.numerator,x.denominator) for x in row] for row in A]).det()
    else:assert len(vals)==1 and min(N)*2*d>=n
    if idx in (4,5,6,8):assert E<=96
    return [92,112,125,2*E+2,2*E+2,2*E+2,112,2*E+2,125][idx-1]

def single(method,filename):
    from importlib import import_module
    from flint import ctx
    mod=import_module('ref.reference' if method=='reference' else method)
    case=json.loads(Path(filename).read_text())
    b=validate(case,int(Path(filename).stem))
    def one():
        t=time.perf_counter_ns()
        if method!='reference':
            prep=mod.setup(case,b)
            mid=time.perf_counter_ns()
            z=mod.evaluate(prep,b)
        else:
            mid=t
            z=mod.solve(case,b)
        end=time.perf_counter_ns()
        assert len(z)==(len(case['N'])+1)*(len(case['N'])+2)//2
        if method=='reference':assert all(x.rad()<2.0**(-b-25) for x in z)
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
    assert [f.stem for f in cases]==['%02d'%i for i in range(1,10)]
    assert len({json.loads(f.read_text())['matrix'][0][0][0]>0 for f in cases[6:]})==2
    for line in Path('heldout/SHA256SUMS').read_text().splitlines():
        digest,name=line.split()
        assert hashlib.sha256((Path('heldout')/name).read_bytes()).hexdigest()==digest
    ref={}
    for f in cases:
        ref[f]=collect('reference',f)
        b=validate(json.loads(f.read_text()),int(f.stem))
        checked(-1,f,'reference',b,ref[f],ref[f])
    for r in range(3):
        for j,f in enumerate(cases):
            b=validate(json.loads(f.read_text()),int(f.stem))
            k=(r+j)%3
            for m in METHODS[k:]+METHODS[:k]:
                try:checked(r,f,m,b,collect(m,f),ref[f])
                except Exception as e:
                    print(json.dumps(dict(case=f.stem,round=r,method=m,b=b,passed=False,exception=str(e))),flush=True)

if __name__=='__main__':
    if len(sys.argv)>1:single(*sys.argv[1:])
    else: race()

