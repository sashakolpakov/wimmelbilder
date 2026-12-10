#!/usr/bin/env python3
"""Small finite comparison of modular, Lucas and elliptic group searches."""
import collections
import json
import random
import statistics
from benchmark_factor_sum_sieve import next_prime
from period_lcm_factor import search as minus_search
from lucas_period_factor import search as plus_search
from elliptic_curve_factor import search as ecm_search
from factor_baselines import rho_floyd
from montgomery_ecm import search as montgomery_search


def main():
    rng=random.Random(812)
    cases=[]
    for _ in range(40):
        p=next_prime(rng.randrange(10000,50000))
        q=next_prime(int(p*rng.uniform(1.15,1.9)))
        cases.append(p*q)
    rows=[]
    for bound in (30,100,300):
        for mode in ('modular','lucas','elliptic_1_curve','elliptic_10_curves','montgomery_1_curve','montgomery_10_curves','rho_floyd'):
            data=[]
            for i,n in enumerate(cases):
                if mode=='modular': r=minus_search(n,bound,2,True)
                elif mode=='lucas': r=plus_search(n,bound,3,True)
                elif mode=='rho_floyd': r=rho_floyd(n,812+i,100000,32)
                elif mode.startswith('montgomery'):
                    r=montgomery_search(n,bound,1 if mode=='montgomery_1_curve' else 10,812+i)
                else: r=ecm_search(n,bound,1 if mode=='elliptic_1_curve' else 10,812+i)
                if r['factor'] is not None:
                    assert 1<r['factor']<n and n%r['factor']==0
                data.append(r)
            rows.append({'bound':bound,'method':mode,'inputs':len(cases),
                         'successes':sum(r['factor'] is not None for r in data),
                         'exits':dict(collections.Counter(r['exit'] for r in data)),
                         'median_seconds':statistics.median(r['seconds'] for r in data),
                         'median_gcd_calls':statistics.median(r['gcd_calls'] for r in data),
                         'median_point_additions':statistics.median(r.get('point_additions',0) for r in data)})
    print(json.dumps(rows,indent=2))


if __name__=='__main__':main()
