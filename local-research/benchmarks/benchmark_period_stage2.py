#!/usr/bin/env python3
"""Compare stage 1 and elementary stage 2 under fixed public bounds."""
import collections
import json
import random
import statistics
from benchmark_factor_sum_sieve import next_prime
from period_stage2 import search


def main():
    rng=random.Random(812)
    cases=[]
    for _ in range(40):
        p=next_prime(rng.randrange(10000,50000))
        q=next_prime(int(p*rng.uniform(1.15,1.9)))
        cases.append(p*q)
    rows=[]
    for b1,b2 in ((10,100),(30,300),(100,1000)):
        for mode,parameter in (('minus',2),('lucas',3)):
            data=[search(n,b1,b2,mode,parameter) for n in cases]
            for n,r in zip(cases,data):
                assert r['factor'] is None or (1<r['factor']<n and n%r['factor']==0)
            rows.append({'B1':b1,'B2':b2,'mode':mode,'cases':len(cases),
                         'exits':dict(collections.Counter(r['exit'] for r in data)),
                         'median_gcds':statistics.median(r['gcd_calls'] for r in data),
                         'median_modular_multiplications':statistics.median(r['modular_multiplications'] for r in data),
                         'median_seconds':statistics.median(r['seconds'] for r in data)})
    print(json.dumps(rows,indent=2))


if __name__=='__main__': main()
