#!/usr/bin/env python3
"""Compare p-1, Lucas p+1 and sequential combination on the same inputs."""
import collections
import json
import random
import statistics
from benchmark_factor_sum_sieve import next_prime
from period_lcm_factor import search as minus_search
from lucas_period_factor import search as plus_search


def main():
    rng=random.Random(812)
    cases=[]
    for _ in range(40):
        p=next_prime(rng.randrange(10000,50000))
        q=next_prime(int(p*rng.uniform(1.15,1.9)))
        cases.append(p*q)
    report=[]
    for bound in (30,100,300):
        minus=[minus_search(n,bound,2,True) for n in cases]
        plus=[plus_search(n,bound,3,True) for n in cases]
        for n,m,p in zip(cases,minus,plus):
            for r in (m,p):
                assert r['factor'] is None or (1<r['factor']<n and n%r['factor']==0)
        report.append({'bound':bound,'cases':len(cases),
                       'p_minus_1_success':sum(r['factor'] is not None for r in minus),
                       'lucas_success':sum(r['factor'] is not None for r in plus),
                       'both_success':sum(m['factor'] is not None and p['factor'] is not None for m,p in zip(minus,plus)),
                       'either_success':sum(m['factor'] is not None or p['factor'] is not None for m,p in zip(minus,plus)),
                       'median_multiplications_if_sequential':statistics.median(m['modular_multiplications']+(p['modular_multiplications'] if m['factor'] is None else 0) for m,p in zip(minus,plus)),
                       'note':'fixed parameters, checkpointed searches; these are finite toy cases'})
    print(json.dumps(report,indent=2))


if __name__=='__main__': main()
