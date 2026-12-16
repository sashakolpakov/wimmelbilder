"""Compare two elliptic CM scalars with the prewritten genus-two charts, per modulus."""
import argparse
import json
from pathlib import Path
from runpy import run_path
from time import process_time

HERE=Path(__file__).resolve().parent
base=run_path(str(HERE/'tensor-diagonal-fast.py'))
models={'j0':[1,0,0,-1], 'j1728':[1,0,0,0,4], 'simple':[1,0,0,0,0,-1]}
uniform=base['ENGINE']['BASE']['uniform']


def coordinates(n,prefix,i):
    return tuple(uniform(n,f'{prefix}/{i}/{j}') for j in ('D','c0','c1'))


def checked_model(n,c,name):
    d,a,b=c
    return base['one'](n,d,(a,b),models[name])


def run(name,n):
    arcs=[(0,0,0),(0,1,0),*(coordinates(n,'formal/arcs',i) for i in (0,1))]
    arr=[]
    for c in arcs:
        z=checked_model(n,c,'simple')
        arr.append(dict(coords=c,simple=z))
    budget=sum(v['simple']['cpu'] for v in arr)
    began=process_time()
    for v in arr:
        for name_ in ('j0','j1728'):
            v[name_]=checked_model(n,v['coords'],name_)
        v['cumulative_scalar_cpu']=process_time()-began
    extra=[]
    idx=0
    while process_time()-began<budget:
        c=coordinates(n,'cm_portfolio/extra',idx)
        t={'coords':c}
        for name_ in ('j0','j1728'):
            t[name_]=checked_model(n,c,name_)
        t['cumulative_scalar_cpu']=process_time()-began
        extra.append(t)
        idx+=1
    return dict(name=name,n=n,arcs=arr,extra=extra,budget=budget,scalar_spent=process_time()-began)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('group',choices=['mixed','repeat'])
    a=p.parse_args()
    file='tensor-three-cyclotomic-small' if a.group=='mixed' else 'tensor-diagonal-cartier-repeat'
    with (HERE/f'tensor-diagonal-cm-portfolio-{a.group}.jsonl').open('w') as out:
        for line in (HERE/(file+'.tsv')).read_text().splitlines():
            name,val=line.split()
            print(json.dumps(run(name,int(val)),separators=(',',':')),file=out,flush=True)
