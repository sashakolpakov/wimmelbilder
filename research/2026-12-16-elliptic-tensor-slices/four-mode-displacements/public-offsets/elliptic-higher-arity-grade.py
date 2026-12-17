"""Native elliptic replay and equal-product-list comparison across dimensions."""
from collections import Counter
from functools import lru_cache
import json
from math import gcd, prod
from pathlib import Path
from runpy import run_path

here=Path(__file__).resolve().parent
native = run_path(str(here/'elliptic-hessian-grade.py'))['local']
arities = [str(k) for k in (4,6,8,12,20)]
panels = {'hard':(28,1),'known':(28,1),'matched':(28,1),
          'first':(480,4),'holdout':(160,2)}
before = json.loads((here/'elliptic-hessian-selector-grading-key.json').read_text())
after = json.loads((here/'elliptic-higher-arity-key.json').read_text())
keys = {p*q:(p,q) for p,q in before.values()}
for row in after.values():
    p,q = row['primes']
    keys[p*q] = p,q


def graded_witness(n,w,primes):
    g, q = int(w['divisor']),int(w['cofactor'])
    assert 1<g<n and g*q==n
    a,b = map(int,w['values'])
    assert gcd(a-b,n)==g
    for r in primes:
        for axes,indices,val in zip(w['lanes'],w['indices'],(a,b)):
            positions=[native(n,i,r,1,64)[j] for i,j in zip(axes,indices)]
            assert prod(positions)%r==val%r
    native.cache_clear()


def stats_for(rows):
    hits={k:{r['id'] for r in rows if r['scans'][k]['witness']} for k in arities}
    result={
        'inputs':len(rows), 'scores':{k:len(v) for k,v in hits.items()},
        'union':len(set.union(*hits.values())),
        'exclusives':{k:len(v-set.union(*(vv for j,vv in hits.items() if j!=k)))
                      for k,v in hits.items()},
        'additional_to_four':{k:len(v-hits['4']) for k,v in hits.items()},
        'lost_from_four':{k:len(hits['4']-v) for k,v in hits.items()},
        'cpu_seconds':{k:round(sum(r['scans'][k]['cpu_s'] for r in rows),4) for k in arities},
    }
    return result


data={}
for panel,(count,shards) in panels.items():
    rows = [json.loads(line) for j in range(shards) for line in
            (here/f'elliptic-higher-arity-{panel}-{j}.jsonl').read_text().splitlines()]
    assert len(rows)==len({r['id'] for r in rows})==count
    native_checks, guards = 0, Counter()
    for r in rows:
        n=int(r['n'])
        for k in arities:
            s=r['scans'][k]
            assert prod(s['widths']) == 1 << (2*r['bits'])
            if s['witness']:
                primes=keys.get(n) or (int(s['witness']['divisor']),int(s['witness']['cofactor']))
                from flint import fmpz
                assert all(fmpz(p).is_prime() for p in primes) and prod(primes)==n
                graded_witness(n,s['witness'],primes)
                native_checks+=1
            if any(1<int(g)<n for lane in s['guards'] for _,_,g in lane):
                guards[k]+=1
    data[panel]=dict(**stats_for(rows),native_witnesses=native_checks,guard_inputs=guards)
    if panel in ('first','holdout'):
        data[panel]['by_prime_bits']={}
        for bits in (23,25,26,28,32):
            group=[r for r in rows if int(r['id'].split('-')[1])==bits]
            data[panel]['by_prime_bits'][bits]=stats_for(group)
    print(panel, data[panel]['scores'],data[panel]['union'],data[panel]['cpu_seconds'])
(here/'elliptic-higher-arity-grade.json').write_text(json.dumps(data,indent=1)+'\n')
