#!/usr/bin/env python3
"""Full-cost block evaluation and CRT oracle for periodic correlations."""
import argparse
import json
import math
import time
from distributed_gcd_sampling import prime


def direct_block(n, start, stop, offsets=(0, 1)):
    if n < 2 or start < 0 or stop < start:
        raise ValueError('require N >= 2 and 0 <= start <= stop')
    checks = 0
    successes = 0
    for x in range(start, stop):
        good = True
        for offset in offsets:
            checks += 1
            if math.gcd(x + offset, n) != 1:
                good = False
                break
        successes += good
    return {'count': successes, 'samples': stop-start, 'gcd_calls': checks}


def oracle_block(p, q, start, stop, offsets=(0, 1)):
    """Count via CRT using supplied factors; never a public-N algorithm."""
    if p == q or not prime(p) or not prime(q) or start < 0 or stop < start:
        raise ValueError('distinct prime factors and valid interval required')
    n = p*q
    # Allowed residue pairs are compactly determined by offsets, but counting
    # each pair separately is O(pq) and intentionally accounted for.
    forbidden_p = {(-v) % p for v in offsets}
    forbidden_q = {(-v) % q for v in offsets}
    q_inv = pow(p, -1, q)
    terms = 0
    count = 0
    for a in range(p):
        if a in forbidden_p:
            continue
        for b in range(q):
            if b in forbidden_q:
                continue
            x = (a + p * (((b-a)*q_inv) % q)) % n
            count += (stop-1-x)//n - (start-1-x)//n
            terms += 1
    return {'count': count, 'residue_pairs_examined': terms, 'uses_factor_oracle': True}


def oracle_block_inclusion(p, q, start, stop, offsets=(0, 1)):
    """CRT inclusion-exclusion: up to |offsets|² intersections, with factors."""
    if p == q or not prime(p) or not prime(q) or start < 0 or stop < start:
        raise ValueError('distinct prime factors and valid interval required')
    n = p*q
    bp = {(-v) % p for v in offsets}
    bq = {(-v) % q for v in offsets}
    def count_mod(a, m):
        return (stop-1-a)//m - (start-1-a)//m
    result = stop-start
    result -= sum(count_mod(a, p) for a in bp)
    result -= sum(count_mod(b, q) for b in bq)
    inv = pow(p, -1, q)
    for a in bp:
        for b in bq:
            crt = (a + p * (((b-a)*inv) % q)) % n
            result += count_mod(crt, n)
    return {'count': result, 'single_residue_terms': len(bp)+len(bq),
            'intersection_terms': len(bp)*len(bq), 'uses_factor_oracle': True}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p', type=int, default=101)
    ap.add_argument('--q', type=int, default=113)
    ap.add_argument('--start', type=int, default=0)
    ap.add_argument('--stop', type=int, default=11413)
    ap.add_argument('--offsets', nargs='+', type=int, default=[0,1])
    args=ap.parse_args()
    n=args.p*args.q
    try:
        started=time.perf_counter(); direct=direct_block(n,args.start,args.stop,args.offsets)
        direct['seconds']=time.perf_counter()-started
        started=time.perf_counter(); oracle=oracle_block_inclusion(args.p,args.q,args.start,args.stop,args.offsets)
        oracle['seconds']=time.perf_counter()-started
        print(json.dumps({'N':n,'start':args.start,'stop':args.stop,'offsets':args.offsets,
                          'direct_public_input':direct,'crt_with_known_factors':oracle},indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
