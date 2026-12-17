"""Count every collision by number of moved lanes on the 28-bit holdout tier."""
import json
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
grad = run_path(str(here / 'elliptic-twenty-normalized-grade.py'))


def counts(lanes, modulus):
    halves = []
    for part in [lanes[:10], lanes[10:]]:
        states = [(1, 0)]
        for vals in part:
            states = [(x*y % modulus, k+(j != 0)) for x,k in states for j,y in enumerate(vals)]
        table = defaultdict(Counter)
        for x,k in states:
            table[x][k] += 1
        halves.append(table)
    tally = Counter()
    left,right = halves
    for value in left.keys() & right.keys():
        for i,a in left[value].items():
            for j,b in right[value].items():
                tally[i+j] += a*b
    return tally


def main():
    keys = json.loads((here / 'elliptic-higher-arity-key.json').read_text())
    results = []
    for path in sorted(here.glob('elliptic-twenty-normalized-holdout-*of*.jsonl')):
        for line in path.read_text().splitlines():
            row = json.loads(line)
            if not row['id'].startswith('arity-28-'):
                continue
            n = int(row['n'])
            p,q = keys[row['id']]['primes']
            assert p*q == n
            vp,_ = grad['odds'](n,p,row['lengths'],'normalized',[])
            vq,_ = grad['odds'](n,q,row['lengths'],'normalized',[])
            inv = pow(p, -1, q)
            vn = [[a+p*((b-a)*inv % q) for a,b in zip(x,y)] for x,y in zip(vp,vq)]
            ap,aq,an = (counts(vals, r) for vals,r in [(vp,p),(vq,q),(vn,n)])
            proper = {k:ap[k]+aq[k]-2*an[k] for k in range(21)}
            assert proper[0] == 0 and min(proper.values()) >= 0
            sparse = {k:v for k,v in proper.items() if v}
            assert bool(sparse) == bool(row['normalized']['section'])
            results.append(dict(id=row['id'], proper_by_moved=sparse, minimum=min(sparse) if sparse else None))
    assert len(results) == 32
    results.sort(key=lambda r:r['id'])
    (here / 'elliptic-twenty-normalized-support.json').write_text(json.dumps(results, indent=2)+'\n')
    print([(r['id'],r['minimum']) for r in results if r['minimum']])


if __name__ == '__main__':
    main()
