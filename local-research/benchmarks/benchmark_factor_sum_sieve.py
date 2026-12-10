#!/usr/bin/env python3
"""Deterministic small, balanced-input CRT-sieve exploration."""
import json
import random
import statistics
from distributed_gcd_sampling import prime
from factor_sum_residue_sieve import sieve, direct


def next_prime(n):
    n = max(3,n|1)
    while not prime(n): n+=2
    return n


def main():
    rng=random.Random(812)
    cases=[]
    for _ in range(40):
        p=next_prime(rng.randrange(10000,50000))
        q=next_prime(int(p*rng.uniform(1.15,1.9)))
        n=p*q
        a=sieve(n); b=direct(n)
        assert a['factor'] and b['factor'] and n%a['factor']==0 and n%b['factor']==0
        cases.append({'N':n,'crt':a,'direct':b})
    summary={'cases':len(cases),
             'median_crt_seconds':statistics.median(c['crt']['seconds'] for c in cases),
             'median_direct_seconds':statistics.median(c['direct']['seconds'] for c in cases),
             'median_crt_square_tests':statistics.median(c['crt']['candidate_square_tests_until_stop'] for c in cases),
             'median_direct_square_tests':statistics.median(c['direct']['square_tests'] for c in cases),
             'median_crt_classes':statistics.median(c['crt']['residue_classes_constructed'] for c in cases),
             'crt_faster_cases':sum(c['crt']['seconds']<c['direct']['seconds'] for c in cases),
             'note':'small deterministic exploration, both scan sums in ascending order'}
    print(json.dumps({'summary':summary,'cases':cases},indent=2))


if __name__ == '__main__':
    main()
