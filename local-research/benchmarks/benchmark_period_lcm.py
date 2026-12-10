#!/usr/bin/env python3
"""Bounded p-1 tests on fixed exploratory balanced and unbalanced inputs."""
import collections
import json
import random
import statistics
from benchmark_factor_sum_sieve import next_prime
from period_lcm_factor import search


def main():
    rng=random.Random(812)
    cases=[]
    for _ in range(40):
        p=next_prime(rng.randrange(10000,50000))
        q=next_prime(int(p*rng.uniform(1.15,1.9)))
        cases.append(p*q)
    report=[]
    for bound in (10,30,100,300):
        for checkpoint in (False,True):
            outputs=[search(n,bound,2,checkpoint) for n in cases]
            for n,r in zip(cases,outputs):
                assert r['factor'] is None or (1<r['factor']<n and n%r['factor']==0)
            report.append({'bound':bound,'checkpoint':checkpoint,'cases':len(cases),
                           'verified_factors':sum(r['factor'] is not None for r in outputs),
                           'exits':dict(collections.Counter(r['exit'] for r in outputs)),
                           'median_modular_multiplications':statistics.median(r['modular_multiplications'] for r in outputs),
                           'median_gcd_calls':statistics.median(r['gcd_calls'] for r in outputs),
                           'median_seconds':statistics.median(r['seconds'] for r in outputs)})
    print(json.dumps(report,indent=2))


if __name__=='__main__': main()
