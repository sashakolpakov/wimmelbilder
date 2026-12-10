#!/usr/bin/env python3
"""Semiprimes with nominally 56 factor bits and different factor-size ratios."""
import collections
import json
import random
import statistics
from benchmark_bit_scaling import next_random_prime
from factor_baselines import rho_floyd
from period_lcm_factor import search as minus
from lucas_period_factor import search as lucas
from montgomery_ecm import search as montgomery


def main():
    rng=random.Random(3107)
    results=[]
    for pbits,qbits in ((16,40),(20,36),(24,32),(28,28)):
        pairs=[]
        for _ in range(10):
            p=next_random_prime(rng,pbits)
            q=next_random_prime(rng,qbits)
            while p==q:q=next_random_prime(rng,qbits)
            pairs.append((p,q))
        for method in ('p_minus_B300','lucas_B300','montgomery_B300_10','rho_100000'):
            data=[]
            for i,(p,q) in enumerate(pairs):
                n=p*q
                if method=='p_minus_B300':r=minus(n,300,2,True)
                elif method=='lucas_B300':r=lucas(n,300,3,True)
                elif method=='montgomery_B300_10':r=montgomery(n,300,10,3107+i)
                else:r=rho_floyd(n,3107+i,100000,32)
                if r['factor'] is not None:
                    assert 1<r['factor']<n and n%r['factor']==0
                data.append(r)
            results.append({'factor_bit_lengths':[pbits,qbits],'method':method,'cases':len(data),
                            'successes':sum(r['factor'] is not None for r in data),
                            'exits':dict(collections.Counter(r['exit'] for r in data)),
                            'median_seconds_all':statistics.median(r['seconds'] for r in data),
                            'median_gcds_all':statistics.median(r['gcd_calls'] for r in data),
                            'pairs_for_evaluation':pairs,'details':data})
    print(json.dumps(results,indent=2))


if __name__=='__main__':main()
