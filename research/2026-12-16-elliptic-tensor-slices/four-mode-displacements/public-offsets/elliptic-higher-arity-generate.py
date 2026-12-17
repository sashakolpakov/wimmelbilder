"""Draw held-out primes by SHAKE rejection and seal the grading key separately."""
from hashlib import shake_256
from math import gcd, prod
from pathlib import Path
import json

from flint import fmpz

here = Path(__file__).resolve().parent
prior = (here/'elliptic-hessian-selector-fresh.tsv', here/'tensor-power-rank-repeat.tsv',
         here/'user-rsa-28-decimals.tsv',here/'elliptic-large-balanced.tsv',
         here.parent.parent/'cubic-reproducibility-audit/known-rsa/N.tsv')
used = prod(int(s.split()[1]) for path in prior for s in path.read_text().splitlines())
rows, key = [], {}
for bits in (23,25,26,28,32):
    for i in range(32):
        label = f'arity-{bits}-{i:02d}'
        primes, counts = [], []
        for axis in ('p','q'):
            attempt = 0
            while True:
                seed = f'elliptic equal-budget holdout v1/{label}/{axis}/{attempt}'.encode()
                val = int.from_bytes(shake_256(seed).digest(4)) % (1 << bits)
                val |= 1 | (1 << (bits-1))
                if gcd(used,val) == 1 and fmpz(val).is_prime():
                    break
                attempt += 1
            primes.append(val)
            counts.append(attempt)
            used *= val
        rows.append(f'{label}\t{prod(primes)}\n')
        key[label] = dict(primes=primes, rejected=counts)
(here/'elliptic-higher-arity-holdout.tsv').write_text(''.join(rows))
(here/'elliptic-higher-arity-key.json').write_text(json.dumps(key,sort_keys=True)+'\n')
