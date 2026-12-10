#!/usr/bin/env python3
"""Compact periodic signals and the cost of extracting hidden subperiods."""
import argparse
import json
import math
import time
from distributed_gcd_sampling import prime


def test(n, candidates):
    start = time.perf_counter()
    results = []
    for t in candidates:
        if t < 1:
            raise ValueError('candidate periods must be positive')
        # gcd reveals whether t shares an unknown prime factor of N.
        g = math.gcd(t, n)
        results.append({'period_candidate': t, 'gcd': g,
                        'nontrivial_factor': g if 1 < g < n else None})
    return {'N': n, 'candidate_count': len(candidates), 'results': results,
            'elapsed_seconds': time.perf_counter() - start}


def correlation_direct(n, shift):
    """Count jointly coprime pairs over a full period using public N only."""
    start = time.perf_counter()
    count = sum(math.gcd(x, n) == 1 and math.gcd(x + shift, n) == 1
                for x in range(n))
    return count, time.perf_counter() - start


def correlation_oracle(p, q, shift):
    return math.prod(r - (1 if shift % r == 0 else 2) for r in (p, q))


def recover_from_c1(n, c1):
    diff = n + 4 - c1
    if diff < 0 or diff % 2:
        return None
    s = diff // 2
    discriminant = s*s - 4*n
    if discriminant < 0:
        return None
    root = math.isqrt(discriminant)
    if root*root != discriminant or (s-root) % 2:
        return None
    a, b = (s-root)//2, (s+root)//2
    return [a, b] if a > 1 and a*b == n else None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p', type=int, default=101)
    ap.add_argument('--q', type=int, default=113)
    ap.add_argument('--candidates', nargs='+', type=int, default=[30, 101, 113, 210, 11413])
    ap.add_argument('--max-direct', type=int, default=1000000,
                    help='maximum N for the full-period direct count')
    args = ap.parse_args()
    if not prime(args.p) or not prime(args.q) or args.p == args.q:
        ap.error('p and q must be distinct primes')
    try:
        n = args.p * args.q
        result = test(n, args.candidates)
        result['correlation'] = {'shift': 1, 'oracle_count_using_factors': correlation_oracle(args.p, args.q, 1)}
        if n <= args.max_direct:
            count, seconds = correlation_direct(n, 1)
            result['correlation'].update({'direct_count': count, 'direct_samples': n,
                                          'direct_seconds': seconds,
                                          'recovered_factors': recover_from_c1(n, count)})
        print(json.dumps(result, indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
