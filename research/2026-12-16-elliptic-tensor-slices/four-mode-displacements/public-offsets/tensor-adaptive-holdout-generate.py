"""Frozen draw without residue conditions, before running the two sections."""
from pathlib import Path
from hashlib import sha256
from math import isqrt
from itertools import combinations
import json

here=Path(__file__).resolve().parent
seed='adaptive-prime-section-holdout-1'
primes=[x for x in range(101,211) if all(x%t for t in range(2,isqrt(x)+1))]
excluded=set()
for f in ('tensor-three-cyclotomic-small.tsv','tensor-diagonal-cartier-repeat.tsv','tensor-five-seven-ordinary.tsv'):
    excluded.update(int(s.split()[1]) for s in (here/f).read_text().splitlines())
pairs=[(p,q) for p,q in combinations(primes,2) if p*q not in excluded]
pairs.sort(key=lambda t:sha256(f'{seed}/{t[0]}/{t[1]}'.encode()).digest())
keys={f'holdout-{i:02d}':list(pair) for i,pair in enumerate(pairs[:16],1)}
data=''.join(f'{name}\t{p*q}\n' for name,(p,q) in keys.items()).encode()
(here/'tensor-adaptive-holdout.tsv').write_bytes(data)
(here/'tensor-adaptive-holdout-key.json').write_text(json.dumps(keys,indent=2)+'\n')
print('eligible, draws, blind SHA256', len(pairs), len(keys), sha256(data).hexdigest())
