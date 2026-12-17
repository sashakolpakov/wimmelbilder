"""Verify the four-restart comparator at the registered native coordinates."""
from collections import Counter
from math import gcd,prod
from pathlib import Path
from runpy import run_path
import json

here=Path(__file__).resolve().parent
local=run_path(str(here/'elliptic-hessian-grade.py'))['local']
keys=json.loads((here/'elliptic-higher-arity-key.json').read_text())
out={}
for panel, shards, expected in [('holdout',2,160),('hard',1,28)]:
    table=Counter()
    cpu=[0.,0.]
    native=0
    seen=set()
    for shard in range(shards):
        def lines(tag):
            return [json.loads(line) for line in (here/f'elliptic-higher-arity-{tag}{panel}-{shard}.jsonl').read_text().splitlines()]
        for r, repeated in zip(lines(''),lines('restarts-'),strict=True):
            assert r['id']==repeated['id'] and r['n']==repeated['n'] and r['id'] not in seen
            seen.add(r['id'])
            assert r['scans']['4']==repeated['runs']['0']
            combined=[r['scans'],repeated['runs']]
            scores=tuple(int(any(v['witness'] for v in family.values())) for family in combined)
            table[str(scores)]+=1
            for i,family in enumerate(combined):
                cpu[i]+=sum(v['cpu_s'] for v in family.values())
            for run in repeated['runs'].values():
                w=run['witness']
                if not w:
                    continue
                n=int(r['n']);g=int(w['divisor'])
                assert 1<g<n and n//g==int(w['cofactor']) and gcd(int(w['values'][0])-int(w['values'][1]),n)==g
                for prime in keys[r['id']]['primes']:
                    for axes,positions,value in zip(w['lanes'],w['indices'],w['values']):
                        assert prod(local(n,i,prime,1,64)[j] for i,j in zip(axes,positions))%prime==int(value)%prime
                local.cache_clear()
                native+=1
    assert len(seen)==expected
    out[panel]=dict(inputs=expected, paired=table, cpu_seconds=list(map(lambda t:round(t,4),cpu)),
                    restart_witnesses=native)
(here/'elliptic-higher-arity-restarts-grade.json').write_text(json.dumps(out,indent=1)+'\n')
print(out)
