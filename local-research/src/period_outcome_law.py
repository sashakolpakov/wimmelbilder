#!/usr/bin/env python3
"""Finite CRT audit of all unit bases for the merged-period gcd test."""
import argparse
import collections
import json
import math
from distributed_gcd_sampling import prime
from period_lcm_factor import prime_powers


def audit(p,q,bound,max_n=100000):
    if not prime(p) or not prime(q) or p==q or p==2 or q==2:
        raise ValueError('distinct odd primes required')
    n=p*q
    if n>max_n:
        raise ValueError('N exceeds exhaustive-audit limit')
    M=math.prod(x for _,x in prime_powers(bound))
    # This formula is an oracle benchmark: p and q are known only in evaluation.
    a=math.gcd(M,p-1)
    b=math.gcd(M,q-1)
    predicted={'none':(p-1-a)*(q-1-b), 'p_only':a*(q-1-b),
               'q_only':(p-1-a)*b, 'collision':a*b}
    actual=collections.Counter()
    for x in range(1,n):
        if math.gcd(x,n)!=1:
            continue
        g=math.gcd(pow(x,M,n)-1,n)
        key={1:'none',p:'p_only',q:'q_only',n:'collision'}.get(g)
        if key is None:
            raise AssertionError('unexpected gcd')
        actual[key]+=1
    return {'N':n,'bound':bound,'prime_factors_oracle':[p,q],
            'exponent_bits':M.bit_length(),'local_root_counts_oracle':[a,b],
            'unit_bases':(p-1)*(q-1),'predicted':predicted,
            'observed':{k:actual[k] for k in predicted},
            'matches':all(actual[k]==v for k,v in predicted.items())}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p',type=int,default=101)
    ap.add_argument('--q',type=int,default=113)
    ap.add_argument('--bound',type=int,default=10)
    args=ap.parse_args()
    try:
        print(json.dumps(audit(args.p,args.q,args.bound),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
