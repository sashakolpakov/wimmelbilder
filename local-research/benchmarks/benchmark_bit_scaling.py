#!/usr/bin/env python3
"""Deterministic seed tests on varied bit lengths, bounded work and explicit caps."""
import collections
import json
import random
import statistics
from factor_baselines import rho_floyd
from period_lcm_factor import search as minus
from lucas_period_factor import search as lucas
from montgomery_ecm import search as montgomery


def prime64(n):
    if n<2 or n>=1<<64:return False
    small=(2,3,5,7,11,13,17,19,23,29,31,37)
    for p in small:
        if n%p==0:return n==p
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    # Deterministic Miller-Rabin bases for n < 2^64.
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a%=n
        if a==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True


def next_random_prime(rng,bits):
    lower=1<<(bits-1); upper=1<<bits
    while True:
        x=rng.randrange(lower,upper)|1
        while x<upper:
            if prime64(x):return x
            x+=2


def main():
    rng=random.Random(619)
    output=[]
    for bits in (16,20,24,28,32):
        pairs=[]
        for _ in range(10):
            p=next_random_prime(rng,bits); q=next_random_prime(rng,bits)
            while q==p:q=next_random_prime(rng,bits)
            pairs.append((p,q))
        for method in ('p_minus_B300','lucas_B300','montgomery_B300_10','montgomery_B1000_10','rho_100000'):
            results=[]
            for i,(p,q) in enumerate(pairs):
                n=p*q
                if method=='p_minus_B300':r=minus(n,300,2,True)
                elif method=='lucas_B300':r=lucas(n,300,3,True)
                elif method=='montgomery_B300_10':r=montgomery(n,300,10,619+i)
                elif method=='montgomery_B1000_10':r=montgomery(n,1000,10,619+i)
                else:r=rho_floyd(n,619+i,100000,32)
                if r['factor'] is not None:
                    assert 1<r['factor']<n and n%r['factor']==0
                results.append(r)
            output.append({'prime_bits':bits,'method':method,'cases':len(pairs),
                           'successes':sum(r['factor'] is not None for r in results),
                           'exits':dict(collections.Counter(r['exit'] for r in results)),
                           'median_seconds_all':statistics.median(r['seconds'] for r in results),
                           'median_gcds_all':statistics.median(r['gcd_calls'] for r in results),
                           'pairs_for_evaluation':pairs,'details':results})
    print(json.dumps(output,indent=2))


if __name__=='__main__':main()
