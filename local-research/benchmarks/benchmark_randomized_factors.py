#!/usr/bin/env python3
"""Equal input/seed/cap comparison; operation types and caps remain distinct."""
import json
import statistics
from factor_baselines import random_gcd,rho_floyd
from quadratic_residue_correlation import random_factor_search

CASES=[(101,113),(1009,1013),(10007,10009),(101,100003)]


def main():
    report=[]
    for p,q in CASES:
        n=p*q
        for method in ('random_gcd','quadratic','rho_floyd'):
            results=[]
            for seed in range(50):
                if method=='random_gcd': r=random_gcd(n,seed,100000)
                elif method=='quadratic': r=random_factor_search(n,seed,100,100000)
                else: r=rho_floyd(n,seed,100000,32)
                if r['factor'] is not None:
                    assert 1<r['factor']<n and n%r['factor']==0
                results.append(r)
            report.append({'N':n,'method':method,'runs':len(results),
                           'verified_successes':sum(r['factor'] is not None for r in results),
                           'median_gcd_calls_including_capped':statistics.median(r['gcd_calls'] for r in results),
                           'median_seconds_including_capped':statistics.median(r['seconds'] for r in results),
                           'caps':'100000 samples or rho steps; selection <=100; rho restarts <=32',
                           'runs_detail':results})
    print(json.dumps(report,indent=2))


if __name__=='__main__': main()
