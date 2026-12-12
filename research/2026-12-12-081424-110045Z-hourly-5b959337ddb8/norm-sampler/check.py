from fractions import Fraction
from math import gcd, prod
import json

fixtures = {9: [3], 15: [3, 5], 25: [5], 35: [5, 7], 77: [7, 11],
            105: [3, 5, 7], 125: [5], 143: [11, 13]}
results = []
for m, primes in fixtures.items():
    units = sum(gcd(u, m) == 1 for u in range(m))
    primitive_pairs = 0
    hits = 0
    for u in range(m):
        for v in range(m):
            if gcd(gcd(u, m), v) == 1:
                primitive_pairs += 1
                if gcd(u, m) > 1:
                    hits += 1
    assert primitive_pairs == units * m + hits
    mean = Fraction(hits, m*m) * Fraction(m, units)
    exact = prod(1 + Fraction(1, p) for p in primes) - 1
    assert mean == exact
    results.append(dict(m=m, units=units, primitive_pairs=primitive_pairs,
                        hits=hits, squared_norm=str(mean)))
print(json.dumps(results, indent=2))
