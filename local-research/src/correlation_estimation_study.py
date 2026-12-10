#!/usr/bin/env python3
"""Finite Monte Carlo precision versus immediate proper-gcd factor discovery."""
import argparse
import json
import math
import numpy as np
from compact_period_experiment import recover_from_c1
from distributed_gcd_sampling import prime


def study(p,q,sizes,repeats,seed):
    if not prime(p) or not prime(q) or p==q or p==2 or q==2:
        raise ValueError('distinct odd primes required')
    n=p*q
    if n>2**62 or repeats<1 or repeats>1000 or any(m<1 or m>1000000 for m in sizes):
        raise ValueError('invalid input or experiment limits')
    actual=(p-2)*(q-2) # factor oracle used for scoring/theoretical variance only
    probability=actual/n
    rng=np.random.default_rng(seed)
    results=[]
    for m in sizes:
        exact=valid=discovery=0
        squared_error=0.0
        for _ in range(repeats):
            x=rng.integers(0,n,size=m,dtype=np.int64)
            g1=np.gcd(x,n); g2=np.gcd(x+1,n)
            hits=int(np.count_nonzero((g1==1)&(g2==1)))
            estimate=round(n*hits/m)
            squared_error+=(estimate-actual)**2
            exact+=estimate==actual
            valid+=recover_from_c1(n,estimate) is not None
            discovery+=bool(np.any(((g1>1)&(g1<n))|((g2>1)&(g2<n))))
        results.append({'samples_per_trial':m,'trials':repeats,'exact_C_count':exact,
                        'factor_from_rounded_estimate_count':valid,
                        'factor_from_any_direct_gcd_count':discovery,
                        'rmse_rounded_estimate':math.sqrt(squared_error/repeats),
                        'ideal_unrounded_standard_deviation':n*math.sqrt(probability*(1-probability)/m)})
    return {'N':n,'factor_oracle':[p,q],'actual_C1_oracle':actual,'seed':seed,'results':results,
            'note':'forced full samples; factor input is for evaluation, not factor search'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p',type=int,default=101)
    ap.add_argument('--q',type=int,default=113)
    ap.add_argument('--sizes',nargs='+',type=int,default=[100,1000,10000,100000])
    ap.add_argument('--repeats',type=int,default=50)
    ap.add_argument('--seed',type=int,default=42)
    args=ap.parse_args()
    try:
        print(json.dumps(study(args.p,args.q,args.sizes,args.repeats,args.seed),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
