#!/usr/bin/env python3
"""Seeded finite controls at three factor sizes; capped and reproducible."""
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
    rng=random.Random(92173)
    results=[]
    for bits in (16,24,32):
        pairs=[]
        for _ in range(50):
            p=next_random_prime(rng,bits); q=next_random_prime(rng,bits)
            while q==p:q=next_random_prime(rng,bits)
            pairs.append((p,q))
        for mode in ('p_minus_B300','lucas_B300','montgomery_B300_10','rho_100000'):
            data=[]
            for i,(p,q) in enumerate(pairs):
                n=p*q
                if mode=='p_minus_B300':r=minus(n,300,2,True)
                elif mode=='lucas_B300':r=lucas(n,300,3,True)
                elif mode=='montgomery_B300_10':r=montgomery(n,300,10,92173+i)
                else:r=rho_floyd(n,92173+i,100000,32)
                if r['factor'] is not None:assert 1<r['factor']<n and n%r['factor']==0
                data.append(r)
            results.append({'prime_bits':bits,'method':mode,'cases':len(data),
                            'verified_successes':sum(r['factor'] is not None for r in data),
                            'exits':dict(collections.Counter(r['exit'] for r in data)),
                            'median_seconds_all':statistics.median(r['seconds'] for r in data),
                            'median_gcds_all':statistics.median(r['gcd_calls'] for r in data),
                            'pairs_for_evaluation':pairs,'details':data})
    print(json.dumps(results,indent=2))


if __name__=='__main__':main()
