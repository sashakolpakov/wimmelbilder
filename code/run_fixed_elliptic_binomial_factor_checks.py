"""Run the 833-input receiver checks with the actual full-gcd evaluator as bit supplier.

Run python3 code/run_fixed_elliptic_binomial_factor_checks.py > results.json.
Requires python-flint. Only fixture construction uses the known test primes;
the receiver and its bit callback receive the composite and scalar index.
"""
from collections import Counter
from functools import cache
from itertools import combinations
from math import prod
import json
from flint import fmpz
from fixed_elliptic_binomial_gcd import binomial_gcd
from check_fixed_elliptic_central_binomial_search import PRIMES, split


def suite():
    numbers = {p**i * q**j for p, q in combinations(PRIMES, 2)
               for i in (1, 2) for j in (1, 2)}
    numbers.update(p**i for p in PRIMES for i in (2, 3, 4))
    for p, q, r in ((19,43,47),(37,41,67),(43,47,59),(79,83,89),(71,73,97),(19,43,101)):
        numbers.update((p*q*r, p**2*q*r**2))
    numbers.update((19**3 * 43, 101**2 * 103))
    return sorted(numbers)


@cache
def bit(n, h):
    return binomial_gcd(n, h) > 1


def run():
    stats = Counter()
    def factor(n):
        if fmpz(n).is_prime():
            return [n]
        report = split(n, bit)
        divisor = report['factor']
        assert 1 < divisor < n and n % divisor == 0
        stats[report['kind']] += 1
        return factor(divisor) + factor(n // divisor)
    numbers = suite()
    for n in numbers:
        fs = factor(n)
        assert prod(fs) == n and all(fmpz(p).is_prime() for p in fs)
    assert len(numbers) == 833
    print(json.dumps({'inputs':len(numbers),'splits':dict(stats),'distinct_public_gcd_calls':bit.cache_info().misses},indent=2))


if __name__ == '__main__':
    run()
