"""Retrospective native grading; keys are loaded only after solver receipts exist."""
import json
import os
import statistics
import subprocess
from collections import Counter
from pathlib import Path

from flint import fmpz


HERE=Path(__file__).resolve().parent
GP="""
memberlog(E,R,G,m,p)={if(ellmul(E,R,m)!=[0],return(-1));if(m%p && ellweilpairing(E,G,R,m)!=1,return(-1));my(j=elllog(E,R,G,m));if(ellmul(E,G,j)!=R,error("logarithm verification"));return(j)}
grade(p,co,targets,starts)={my(E=ellinit([0,co[1],0,co[2],co[3]],p),card=ellcard(E),res=[p,card]);for(i=1,2,my(G=Mod(1,p)*starts[i],m=ellorder(E,G,card));res=concat(res,[m]);for(j=1,2,res=concat(res,[memberlog(E,Mod(1,p)*targets[j],G,m,p)])));print(res)}
"""


def main():
    data={}; gp_lines=[]; labels=[]; censuses={}
    for group in ('holdout','known','matched','hard'):
        lines=(HERE/f'bielliptic-prescribed-row-{group}.jsonl').read_text().splitlines()
        data[group]=[json.loads(line) for line in lines]
    keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    for group,rows in data.items():
        census=Counter()
        for row in rows:
            n=int(row['n']); cfg=row['setup']
            assert 'factor' not in cfg
            d=cfg['D'];census['rows']+=1;census['D_tickets']+=cfg['pilot_trials']
            census['parameter_tickets']+=cfg['pair_trials']
            for key in ('natural','B','scalar_0','scalar_1'):
                census[key+'_trials']+=row[key]['counts']['searched']
                census[key+'_factors']+=int(bool(row[key]['hits']))
            if group=='hard':
                continue
            pq=list(map(int,keys[str(n)])); assert pq[0]*pq[1]==n
            assert sorted(int(fmpz(d).jacobi(fmpz(p))) for p in pq)==[-1,1]
            p=next(p for p in pq if int(fmpz(d).jacobi(fmpz(p)))==1)
            a,b,c=[int(v)%p for v in cfg['e2']]
            s=int(fmpz(d).sqrtmod(fmpz(p)));h=int(cfg['h'])%p;k=int(cfg['k'])%p
            pts=[[(h*(-d+i*k*s))%p,(i*k*h*h*s)%p] for i in (1,-1)]
            assert len({(t,i*w%p) for t,w in pts for i in (1,-1)})==4
            for t,w in pts:
                assert w*w%p==(((t+a)*t+b)*t+c)%p
                assert (w-h*(t+h*d))%p==0 and (t+h*h)%p!=0
            census['actual_native_four_vs_zero']+=1
            if group=='holdout':
                starts=[[int(v)%p for v in q] for q in cfg['starts']]
                gp_lines.append(f"grade({p},{[a,b,c]},{pts},{starts})");labels.append(row['name'])
        censuses[group]=census
    run=subprocess.run(['gp','-fq'],input=GP+'\n'+'\n'.join(gp_lines)+'\n',text=True,capture_output=True,check=True)
    if run.stderr.strip():
        raise RuntimeError(run.stderr)
    lines=[json.loads(l) for l in run.stdout.splitlines() if l.startswith('[')]
    assert len(lines)==len(labels)==160
    local={};summary={x:{} for x in ('natural','B')}
    for name,v in zip(labels,lines):
        local[name]=dict(split_prime=v[0],curve_order=v[1])
        for lane,m,j1,j2 in [('natural',*v[2:5]),('B',*v[5:8])]:
            logs=sorted({s*j%m for j in (j1,j2) if j>=0 for s in (1,-1)})
            first=min((j if j>=2 else j+m for j in logs),default=None)
            assert first is None or first>2049
            if lane=='B':
                assert len(logs) in (0,4)
            local[name][lane]=dict(subgroup_order=m,root_indices=logs,first_index_from_two=first)
    for lane in summary:
        accessible=[v[lane]['first_index_from_two'] for v in local.values() if v[lane]['root_indices']]
        summary[lane]=dict(accessible=len(accessible),minimum=min(accessible),median=statistics.median(accessible),
                           maximum=max(accessible),histogram=dict(Counter(len(v[lane]['root_indices']) for v in local.values())))
    out={"panels":censuses,"small_native_subgroups":local,"small_summary":summary}
    (HERE/'bielliptic-prescribed-row-grade.json').write_text(json.dumps(out,indent=1)+'\n')
    print(summary)
    

if __name__=='__main__':
    main()

