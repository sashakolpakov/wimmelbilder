#!/usr/bin/env python3
"""Bounded multi-base search through intermediate powers of one merged period."""
import argparse
import collections
import json
import math
import random
import time
from period_collision_recovery import search


def run(n,bound,base_budget,seed):
    if n<5 or n%2==0 or base_budget<1:
        raise ValueError('odd N >= 5 and positive base budget required')
    started=time.perf_counter(); rng=random.Random(seed)
    results=[]
    for _ in range(base_budget):
        base=rng.randrange(2,n)
        result=search(n,bound,base)
        results.append(result)
        if result['factor'] is not None:
            break
    return {'N':n,'bound':bound,'seed':seed,'base_budget':base_budget,
            'bases_tested':len(results),'factor':results[-1]['factor'],
            'outcomes':dict(collections.Counter(r['exit'] for r in results)),
            'gcd_calls':sum(r['gcd_calls'] for r in results),
            'modular_multiplications':sum(r['modular_multiplications'] for r in results),
            'seconds':time.perf_counter()-started}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--bound',type=int,default=25)
    ap.add_argument('--bases',type=int,default=10)
    ap.add_argument('--seed',type=int,default=42)
    args=ap.parse_args()
    try:
        print(json.dumps(run(args.n,args.bound,args.bases,args.seed),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
