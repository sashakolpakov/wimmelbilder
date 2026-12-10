#!/usr/bin/env python3
"""Inspect the common period of superposed small-prime divisibility cycles."""
import argparse
import json
import math
from distributed_gcd_sampling import prime


def wheel(primes, max_period=2_000_000):
    if not primes or len(set(primes)) != len(primes) or not all(prime(p) for p in primes):
        raise ValueError('supply distinct prime numbers')
    period = math.prod(primes)
    if period > max_period:
        raise ValueError('period exceeds experiment limit')
    # This is the coprimality wheel, not a prime indicator.
    allowed = [x for x in range(period) if math.gcd(x, period) == 1]
    gaps = [((allowed[(i+1) % len(allowed)] - x) % period) or period
            for i, x in enumerate(allowed)]
    return {'primes': primes, 'period': period, 'base_cycles_per_integer': 1 / period,
            'allowed_count': len(allowed), 'allowed_residues': allowed,
            'cyclic_gaps': gaps}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--primes', type=int, nargs='+', default=[2, 3, 5])
    args = ap.parse_args()
    try:
        print(json.dumps(wheel(args.primes), indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
