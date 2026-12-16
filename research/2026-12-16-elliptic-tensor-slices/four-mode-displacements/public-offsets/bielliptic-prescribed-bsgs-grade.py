"""Independent prime-field grading for the marked quadratic point BSGS."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import chain
import json
from pathlib import Path
from runpy import run_path
import statistics
from flint import fmpz

HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/'bielliptic-prescribed-row.py'))
M=512


def neg(p,r):
    return None if p is None else (p[0],-p[1]%r)


def sm(p,q,r,co):
    if p is None:return q
    if q is None:return p
    x,y=p;t,w=q
    if x==t:
        if (y+w)%r==0:return None
        num=(3*x*x+2*co[0]*x+co[1])%r; den=2*y%r
    else:
        num=(w-y)%r;den=(t-x)%r
    m=num*pow(fmpz(den),-1,r)%r
    X=(m*m-co[0]-x-t)%r
    return int(X),int((m*(x-X)-y)%r)


def true_indices(r,cfg,lane,m):
    co=[int(x)%r for x in cfg['e2']]
    origin=tuple(int(x)%r for x in cfg['starts'][int(lane=='B')])
    d,h,k=cfg['D'],int(cfg['h'])%r,int(cfg['k'])%r
    s=int(fmpz(d).sqrtmod(r))
    targets=[((-h*d+i*k*h*s)%r,j*k*h*h*s%r) for i in (1,-1) for j in (1,-1)]
    assert len(set(targets))==4
    tab=defaultdict(list); tab[None].append(0);cur=None
    for j in range(1,m+1):
        cur=sm(cur,origin,r,co)
        tab[cur].append(j);tab[neg(cur,r)].append(-j)
    step=sm(cur,cur,r,co);result=set()
    for i in range(m):
        G=(2*i+1)*m
        for t in targets:
            result.update(G+b for b in tab.get(sm(t,neg(cur,r),r,co),()))
        cur=sm(cur,step,r,co)
    return result


def scalar_indices(r,start,d,cap):
    s=int(fmpz(d).sqrtmod(r))
    return set(chain.from_iterable(range((t-start)%r,cap+1,r) for t in (s,-s)))


def main():
    keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    graded=json.loads((HERE/'bielliptic-prescribed-row-grade.json').read_text())['small_native_subgroups']
    summary={}
    for group in ('holdout','known','matched','hard'):
        data=[json.loads(l) for l in (HERE/f'bielliptic-prescribed-bsgs-{group}.jsonl').read_text().splitlines()]
        cpu={r['name']:r for r in (json.loads(l) for l in (HERE/f'bielliptic-prescribed-cpu-{group}.jsonl').read_text().splitlines())}
        assert len(data)==len(cpu)==(160 if group=='holdout' else 28)
        saved=Counter(); times=Counter();wins={k:set() for k in ('natural','B','scalar0','scalar1','cpu_scalar')}
        for row in data:
            name=row['name']; n=int(row['n']); cfg=BASE['setup'](n); d=cfg['D']
            extra=cpu[name]
            times['source']+=row['setup_cpu'];times['total']+=row['total_cpu']
            times['elliptic']+=row['natural']['cpu']+row['B']['cpu']
            times['scalar']+=row['scalar_prep_cpu']+sum(v['cpu'] for v in row['scalars'])
            for q in ('natural','B'):
                assert row[q]['guard'] is None and row[q]['babies']==row[q]['giants']==M
                if row[q]['hits']:wins[q].add(name)
                saved[q+'_index_hits']+=len(row[q]['hits'])
            for i,rec in enumerate(row['scalars']):
                if rec['hits']:wins['scalar'+str(i)].add(name)
                saved['scalar_index_hits']+=len(rec['hits'])
            if extra['hits']:wins['cpu_scalar'].add(name)
            saved['cpu_intervals']+=extra['completed']
            if group=='hard':continue
            pq=list(map(int,keys[str(n)])); assert pq[0]*pq[1]==n
            r=next(v for v in pq if int(fmpz(d).jacobi(v))==1)
            for q in ('natural','B'):
                indices=true_indices(r,cfg,q,M)
                assert {(u,v) for u,v in row[q]['hits']}=={(u,r) for u in indices},(group,name,q)
                if group=='holdout':
                    native=graded[name][q]
                    logs={j for start in native['root_indices'] for j in range(start,row['cap']+1,native['subgroup_order'])}
                    assert indices==logs
            for rec in row['scalars']:
                assert {(u,v) for u,v in rec['hits']}=={(u,r) for u in scalar_indices(r,int(rec['start']),d,row['cap'])}
            published={lane:{(u,v) for u,v in hits} for lane,hits in extra['hits']}
            for lane in range(extra['completed']):
                start=BASE['uniform'](n,f'bsgs/scalar/{lane}')
                assert published.get(lane,set())=={(u,r) for u in scalar_indices(r,start,d,row['cap'])}
        ec=wins['natural']|wins['B']; standard=wins['scalar0']|wins['scalar1'];budget=wins['cpu_scalar']
        summary[group]=dict(n_inputs=len(data),splits={k:len(v) for k,v in wins.items()},
              elliptic_union=len(ec),scalar_union=len(standard),both_equal_cap=len(ec&standard),
              both_cpu_matched=len(ec&budget),counts=saved,cpu_seconds=times,
              min_median_max_cpu_intervals=[min(v['completed'] for v in cpu.values()),
              statistics.median(v['completed'] for v in cpu.values()),max(v['completed'] for v in cpu.values())])
    (HERE/'bielliptic-prescribed-bsgs-grade.json').write_text(json.dumps(summary,indent=1)+'\n')
    print(summary)


if __name__=='__main__':
    main()

