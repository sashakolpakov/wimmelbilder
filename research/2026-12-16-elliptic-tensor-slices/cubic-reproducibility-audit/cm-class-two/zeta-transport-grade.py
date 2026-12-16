"""Independently grade the bounded panel, a small true positive and the local incidence bound."""
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import gcd
from pathlib import Path
import runpy

from flint import fmpz
from division_derivative import evaluate

HERE=Path(__file__).resolve().parent
solver=runpy.run_path(str(HERE/'zeta-transport-panel.py'))


def fibre_check():
    cases=0
    fibres=0
    pair_count=0
    max_size=0
    for r in range(7,120):
        if not fmpz(r).is_prime():
            continue
        for a,b in ((-1,0),(0,1),(-3,5)):
            if (4*a**3+27*b*b)%r==0:
                continue
            points=[(x,y) for x in range(r) for y in range(r) if (y*y-x**3-a*x-b)%r==0]
            n=127*r
            if gcd(n,len(points)+1)!=1:
                continue
            sums={}
            jets={}
            for x,y in points:
                if x not in jets:
                    val,div=evaluate(n,a,b,x)
                    assert gcd(val,r)==1
                    jets[x]=2*div*pow(val,-1,r)%r
                z=jets[x]*y%r
                sums.setdefault(z,[]).append((x,y))
            cases+=1
            for verts in sums.values():
                fibres+=1
                max_size=max(max_size,len(verts))
                assert len(verts)*(len(verts)-1)<=2*len(points)
                used=Counter()
                for (x,y),(u,v) in combinations_with_replacement(verts,2):
                    if x==u and (y+v)%r==0:
                        continue
                    k=(3*x*x+a)*pow(2*y,-1,r)%r if x==u else (y-v)*pow(x-u,-1,r)%r
                    X=(k*k-x-u)%r;Y=(k*(x-X)-y)%r
                    used[X,Y]+=1 if (x,y)==(u,v) else 2
                    pair_count+=1
                assert max(used.values(),default=0)<=2
    return dict(fields_and_models=cases,fibres=fibres,nonvertical_unordered_pairs=pair_count,
                largest_fibre=max_size)


def grades(cohort):
    file=HERE/f'zeta-transport-{cohort}.jsonl'
    rs=list(map(json.loads,file.read_text().splitlines()))
    scores={s:[] for s in ('guard','seed','transport')}
    seconds=0;stage_count=0;matched=0
    for r in rs:
        n=int(r['n'])
        for d in r['data']:
            seconds+=d['cpu_seconds'];stage_count+=d['step_count']
            matched+=bool(d.get('source_seed_matched'))
            if d['guard']:
                _,name,g=d['guard']
                if 1<g<n:
                    assert n%g==0
                    scores['guard'].append([r['id'],name,g,n//g])
            for j,g in d['jet_hits']:
                if 1<g<n:
                    assert n%g==0
                    scores['seed' if j==0 else 'transport'].append([r['id'],j,g,n//g])
    return dict(moduli=len(rs),starts=sum(len(r['data']) for r in rs),transported=stage_count,
                matched_prior_seeds=matched,cpu_seconds=round(seconds,4),sha256=sha256(file.read_bytes()).hexdigest(),
                factors=scores)


def positive_control():
    n=2627;x=2
    data=solver['site'](n,-1,0,x,256)
    replay=solver['site'](n,-1,0,x,12,grade=True)
    assert not data['guard'] and data['jet_hits'][0]==[2,71] and n//71==37 and 71*37==n
    return dict(n=n,A=-1,B=0,x=x,data=data,direct=replay)


if __name__=='__main__':
    out=dict(local=fibre_check(),positive=positive_control(),
             panels={s:grades(s) for s in ('ordinary','holdout','historical','hard')})
    (HERE/'zeta-transport-grade.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['local'])
