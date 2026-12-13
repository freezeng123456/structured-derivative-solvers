import statistics as st,json,csv
from pathlib import Path
from collections import defaultdict
med=st.median
rec=[json.loads(l) for l in open('raw.jsonl')]
assert len({(r['round'],r['case'],r['method']) for r in rec})==len(rec)
rows=defaultdict(lambda:defaultdict(list))
for r in rec:rows[r['case']][r['method']].append(r)
methods=['residue','hermite','taylor','unit']
for name in methods:
    v=[r for r in rec if r['method']==name and r['round']==0]
    print(name,len(v),sum(len(r['errors']) for r in v),max(r['errors'][0] for r in v),max(max(r['errors'][1:]) for r in v),sum(not r['ok'] for r in rec if r['method']==name))
with open('measurements.csv','w') as f,open('comparisons.csv','w') as g:
    w=csv.writer(f);z=csv.writer(g)
    w.writerow('case,method,stride,pass,max_value_err,max_grad_err,setup_ms,first_ms,warm_kernel_ms,total_ms,peak_mib'.split(','))
    z.writerow('case,order,first_ratio,total_ratio,candidate_ms,hermite_ms,taylor_ms,unit_ms,candidate_mib,hermite_mib,taylor_mib,unit_mib'.split(','))
    ratios=[]
    for case in sorted(rows):
        tab=rows[case];qual={}
        n,*dat=Path('heldout/'+case+'.txt').read_text().split()
        for name,r in tab.items():
            assert [x['round'] for x in r]==[0,1,2]
            qual[name]=all(x['ok'] for x in r)
            w.writerow([case,name,r[0]['stride'],qual[name],max(x['errors'][0] for x in r),max(max(x['errors'][1:]) for x in r),*[med(x[k]*1000 for x in r) for k in ('setup','first','warm','total')],med(x['peak']/2**20 for x in r)])
        def ratio(k):
            if not qual['residue']:return 0
            return med(min(tab[name][j][k] for name in tab if name!='residue' and qual[name])/tab['residue'][j][k] for j in range(3))
        ratios.append([ratio(k) for k in ('first','total')])
        m=[med(x[k]*scale for x in tab[name]) if name in tab else None for k,scale in [('total',1000),('peak',1/2**20)] for name in methods]
        z.writerow([case,sum(map(int,dat[:int(n)])),*ratios[-1],*m])
        print(case,tab['residue'][0]['stride'],' '.join('%.3g'%x if x!=None else '-' for x in [*ratios[-1],*m]))
    for i,k in enumerate(['first','total']):
        print(k,sum(r[i]>1 for r in ratios),med(r[i] for r in ratios))
