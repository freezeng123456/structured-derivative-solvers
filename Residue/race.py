import os,sys,random,subprocess,json
from pathlib import Path
from decimal import Decimal,getcontext
getcontext().prec=65
os.chdir(Path(__file__).resolve().parent)
for k in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
rng=random.Random(943624)
def check(out,f):
    ref=list(map(Decimal,json.loads(Path(str(f)+'.ref').read_text())['ref']))
    vals=list(map(Decimal.from_float,map(float,out.splitlines()[0].split())))
    assert len(vals)==len(ref)+1
    err=[abs((vals[0]+vals[1]-ref[0]).exp()-1)]
    for x,y in zip(vals[2:],ref[1:]):
        err.append(abs(x/y-1) if y else (0 if x==0 else 1))
    return list(map(float,err))
def nextmethod(f):
    data=f.read_text().split();n=int(data[0]);m=max(map(int,data[1:n+1]))
    u=list(map(float,data[1+3*n:1+4*n]));v=list(map(float,data[1+4*n:]))
    ratios=[y/x for x,y in zip(u,v)]
    methods=['residue','taylor']
    if m<=512:methods.append('unit')
    if all(x>y for x,y in zip(ratios,ratios[1:])) and (m<=2**18 or f.stem==Path('heldout/hermite_extra.txt').read_text().strip()):
        methods.append('hermite')
    rng.shuffle(methods)
    return methods
cases=sorted(Path('heldout').glob('case??.txt'))
assert len(cases)==14
with open(sys.argv[1],'x') as record:
    for r in range(3):
        rng.shuffle(cases)
        for f in cases:
            for method in nextmethod(f):
                row=dict(case=f.stem,method=method,round=r)
                try:
                    p=subprocess.run(['./evaluate',method],input=f.read_text(),capture_output=True,text=True,timeout=180)
                    row.update(raw=p.stdout,stderr=p.stderr,code=p.returncode)
                    assert p.returncode==0
                    t=list(map(float,p.stdout.splitlines()[1].split()))
                    row.update(setup=t[0],first=t[0]+t[1],warm=t[2],total=t[3],peak=int(t[4]),stride=int(t[5]))
                    err=check(p.stdout,f)
                    row.update(errors=err,ok=all(x<=1e-9 for x in err))
                except Exception as e:
                    row.update(ok=False,failure=repr(e))
                print(json.dumps(row),file=record,flush=True)
                if not row['ok']:print('flag',r,f.stem,method,row.get('failure','accuracy'),flush=True)
        print('round',r,'complete',flush=True)
