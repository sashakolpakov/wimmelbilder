"""Freeze unstratified, size-matched prime pairs before solving their products."""
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
SEED = "rumor/cyclotomic-5-vs-7/matched-ordinary/v1/2026-12-16"
PRIMES = [p for p in range(173, 346) if all(p % d for d in range(2, isqrt(p) + 1))]
PAIRS = sorted(combinations(PRIMES, 2),
               key=lambda ab: sha256(f"{SEED}/{ab[0]}/{ab[1]}".encode()).digest())[:12]
keys = {f"ordinary-{i:02d}": [p, q] for i, (p, q) in enumerate(PAIRS, 1)}
data = "".join(f"{name}\t{p*q}\n" for name, (p, q) in keys.items())
for historical in ('tensor-three-cyclotomic-small.tsv', 'tensor-diagonal-cartier-repeat.tsv'):
    old = {int(line.split()[1]) for line in (HERE / historical).read_text().splitlines()}
    assert old.isdisjoint({p*q for p, q in PAIRS})
(HERE / 'tensor-five-seven-ordinary.tsv').write_text(data)
(HERE / 'tensor-five-seven-ordinary-key.json').write_text(json.dumps(keys, indent=2) + '\n')
print('inputs', sha256(data.encode()).hexdigest())
