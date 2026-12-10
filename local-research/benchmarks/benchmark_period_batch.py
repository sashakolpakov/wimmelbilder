#!/usr/bin/env python3
"""Compare stage-2 gcd batch sizes on the same deterministic inputs."""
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
    report=[]
    for mode,param in (('minus',2),('lucas',3)):
        for batch in (1,4,16,64):
            outputs=[search(n,30,300,mode,param,batch) for n in cases]
            for n,r in zip(cases,outputs):
                assert r['factor'] is None or (1<r['factor']<n and n%r['factor']==0)
            report.append({'mode':mode,'batch':batch,'cases':len(cases),
                           'successes':sum(r['factor'] is not None for r in outputs),
                           'median_gcd_calls':statistics.median(r['gcd_calls'] for r in outputs),
                           'median_multiplications':statistics.median(r['modular_multiplications'] for r in outputs),
                           'median_seconds':statistics.median(r['seconds'] for r in outputs),
                           'collision_rechecks_total':sum(r['batch_collision_rechecks'] for r in outputs)})
    print(json.dumps(report,indent=2))


if __name__=='__main__': main()
