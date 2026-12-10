#!/usr/bin/env python3
"""Randomly sample the two-shift gcd signal and keep any factor found."""
import argparse
import json
import math
import random
import time


def sample_factor(n, seed, max_samples):
    if n < 3 or n%2==0 or max_samples < 1:
        raise ValueError('N must be odd >= 3, max_samples >= 1')
    rng=random.Random(seed)
    started=time.perf_counter()
    gcd_calls=0
    n_hits=0
    for trial in range(1,max_samples+1):
        x=rng.randrange(n)
        for y in (x,x+1):
            gcd_calls+=1
            g=math.gcd(y,n)
            if 1<g<n:
                return {'N':n,'seed':seed,'max_samples':max_samples,'samples':trial,
                        'gcd_calls':gcd_calls,'trivial_full_gcds':n_hits,
                        'factor':g,'seconds':time.perf_counter()-started}
            if g==n:
                n_hits+=1
    return {'N':n,'seed':seed,'max_samples':max_samples,'samples':max_samples,
            'gcd_calls':gcd_calls,'trivial_full_gcds':n_hits,
            'factor':None,'seconds':time.perf_counter()-started}


def theoretical_probability(p,q):
    """For odd, distinct primes; used solely for experiment validation."""
    n=p*q
    return (n-(p-2)*(q-2)-2)/n


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--seed',type=int,default=42)
    ap.add_argument('--max-samples',type=int,default=1000000)
    args=ap.parse_args()
    try:
        print(json.dumps(sample_factor(args.n,args.seed,args.max_samples),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
