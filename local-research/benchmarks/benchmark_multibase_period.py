#!/usr/bin/env python3
"""Count verified outcomes and complete work of bounded multi-base retries."""
import collections
import json
import random
import statistics
from benchmark_factor_sum_sieve import next_prime
from benchmark_hard_periods import hard_pairs
from multibase_period_recovery import run


def main():
    rng=random.Random(812)
    ordinary=[]
    for _ in range(40):
        p=next_prime(rng.randrange(10000,50000))
        q=next_prime(int(p*rng.uniform(1.15,1.9)))
        ordinary.append((p,q))
    output=[]
    for label,pairs in (('ordinary',ordinary),('hard_oracle_selected',hard_pairs())):
        for bound in (100,300):
            for budget in (1,4,16):
                results=[run(p*q,bound,budget,221+i) for i,(p,q) in enumerate(pairs)]
                for (p,q),r in zip(pairs,results):
                    if r['factor'] is not None:
                        assert 1<r['factor']<p*q and p*q%r['factor']==0
                output.append({'dataset':label,'inputs':len(pairs),'bound':bound,'base_budget':budget,
                               'successes':sum(r['factor'] is not None for r in results),
                               'total_bases_tested':sum(r['bases_tested'] for r in results),
                               'median_gcds':statistics.median(r['gcd_calls'] for r in results),
                               'median_multiplications':statistics.median(r['modular_multiplications'] for r in results),
                               'median_seconds':statistics.median(r['seconds'] for r in results)})
    print(json.dumps(output,indent=2))


if __name__=='__main__':main()
