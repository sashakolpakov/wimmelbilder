#!/usr/bin/env python3
"""Examine powers inside a merged period to recover otherwise hidden factors."""
import argparse
import json
import math
import time
from period_lcm_factor import prime_powers,modular_pow_count


def search(n,bound,base):
    if n<5 or n%2==0 or bound<2 or bound>200000 or base<2:
        raise ValueError('odd N >= 5, bound 2..200000, base >= 2 required')
    start=time.perf_counter()
    powers=prime_powers(bound)
    merged=math.prod(power for _,power in powers)
    bits=merged.bit_length()
    s=(merged & -merged).bit_length()-1
    odd=merged>>s
    result={'N':n,'bound':bound,'base':base,'merged_exponent_bits':bits,
            'merged_exponent_factors':len(powers),'two_adic_valuation':s,
            'modular_multiplications':0,'gcd_calls':0,'steps':0,
            'factor':None,'exit':None}
    g=math.gcd(base,n); result['gcd_calls']+=1
    if 1<g<n:
        result.update(factor=g,exit='base_gcd',seconds=time.perf_counter()-start)
        return result
    if g==n:
        result.update(exit='nonunit_base',seconds=time.perf_counter()-start)
        return result
    x,c=modular_pow_count(base%n,odd,n)
    result['modular_multiplications']+=c
    for step in range(s+1):
        g=math.gcd(x-1,n)
        result['gcd_calls']+=1
        result['steps']+=1
        if 1<g<n:
            result.update(factor=g,exit='intermediate_factor',
                          witness=x,step=step,seconds=time.perf_counter()-start)
            return result
        if x==1:
            result.update(exit='collision_without_split',
                          witness=x,step=step,seconds=time.perf_counter()-start)
            return result
        if step<s:
            x=x*x%n
            result['modular_multiplications']+=1
    result.update(exit='period_not_reached',witness=x,seconds=time.perf_counter()-start)
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--bound',type=int,default=25)
    ap.add_argument('--bases',nargs='+',type=int,default=[2,3])
    args=ap.parse_args()
    try:
        print(json.dumps([search(args.n,args.bound,a) for a in args.bases],indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
