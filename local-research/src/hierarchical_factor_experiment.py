#!/usr/bin/env python3
"""Deterministic toy factor search with sequential and block-product variants."""
import argparse
import json
import math
import time


def factor(n, block=1):
    if n < 4 or block < 1:
        raise ValueError('N >= 4 and block >= 1 required')
    start = time.perf_counter()
    end = math.isqrt(n) + 1
    stats = {'N': n, 'block': block, 'factors': None, 'multiplications': 0,
             'gcd_calls': 0, 'candidates_in_products': 0, 'descent_nodes': 0}

    def product_gcd(lo, hi):
        prod = 1
        for x in range(lo, hi):
            prod = prod * x % n
            stats['multiplications'] += 1
            stats['candidates_in_products'] += 1
        stats['gcd_calls'] += 1
        return math.gcd(prod, n)

    def isolate(lo, hi, g):
        if 1 < g < n:
            return g
        if g == 1 or hi - lo <= 1:
            return None
        mid = (lo + hi) // 2
        for a, b in ((lo, mid), (mid, hi)):
            stats['descent_nodes'] += 1
            found = isolate(a, b, product_gcd(a, b))
            if found is not None:
                return found
        return None

    for lo in range(2, end, block):
        hi = min(lo + block, end)
        found = isolate(lo, hi, product_gcd(lo, hi))
        if found is not None:
            stats['factors'] = [found, n // found]
            break
    stats['seconds'] = time.perf_counter() - start
    return stats


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n', type=int, default=101*113)
    ap.add_argument('--blocks', type=int, nargs='+', default=[1, 16, 64, 256])
    args = ap.parse_args()
    try:
        print(json.dumps([factor(args.n, b) for b in args.blocks], indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
