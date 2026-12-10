#!/usr/bin/env python3
"""Adversarial toy set selected using factor knowledge for evaluation only."""
import collections
import json
import random
import statistics
from period_lcm_factor import prime_powers,search as minus
from lucas_period_factor import search as plus
from period_stage2 import search as stage2
from elliptic_curve_factor import search as elliptic
from factor_baselines import rho_floyd


def largest_prime_factor(n):
    p=2
    largest=1
    while p*p<=n:
        while n%p==0:
            largest=p; n//=p
        p+=1
    return max(largest,n)


def hard_pairs():
    # p-1 and p+1 both have a large prime divisor, chosen with oracle access.
    candidates=[p for p,_ in prime_powers(80000) if p>=10000
                and largest_prime_factor(p-1)>300 and largest_prime_factor(p+1)>300]
    rng=random.Random(301)
    pairs=[]
    while len(pairs)<30:
        p,q=sorted(rng.sample(candidates,2))
        if q<2*p and (p,q) not in pairs: pairs.append((p,q))
    return pairs


def main():
    pairs=hard_pairs()
    rows=[]
    for mode in ('p_minus','lucas','minus_stage2','lucas_stage2','elliptic_10','rho'):
        results=[]
        for i,(p,q) in enumerate(pairs):
            n=p*q
            if mode=='p_minus': r=minus(n,100,2,True)
            elif mode=='lucas': r=plus(n,100,3,True)
            elif mode=='minus_stage2': r=stage2(n,100,300,'minus',2,16)
            elif mode=='lucas_stage2': r=stage2(n,100,300,'lucas',3,16)
            elif mode=='elliptic_10': r=elliptic(n,100,10,301+i)
            else: r=rho_floyd(n,301+i,100000,32)
            if r['factor'] is not None:
                assert 1<r['factor']<n and n%r['factor']==0
            results.append(r)
        rows.append({'method':mode,'inputs':len(pairs),
                     'successes':sum(r['factor'] is not None for r in results),
                     'exits':dict(collections.Counter(r['exit'] for r in results)),
                     'median_gcd_calls':statistics.median(r['gcd_calls'] for r in results),
                     'median_seconds':statistics.median(r['seconds'] for r in results)})
    print(json.dumps({'selection':'oracle p±1 largest prime factors >300; 30 balanced toy pairs',
                      'pairs_for_evaluation':pairs,'methods':rows},indent=2))


if __name__=='__main__':main()
