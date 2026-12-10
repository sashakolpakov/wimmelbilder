#!/usr/bin/env python3
"""Elementary bounded second-stage scans for modular and Lucas periods."""
import argparse
import json
import math
import time
from period_lcm_factor import prime_powers,modular_pow_count
from lucas_period_factor import lucas_v_index


def search(n,b1,b2,mode='minus',parameter=2,batch=1):
    if n<5 or n%2==0 or not 2<=b1<b2<=1_000_000 or mode not in ('minus','lucas') or batch<1:
        raise ValueError('odd N >= 5, 2 <= B1 < B2 <= 1000000, valid mode and positive batch required')
    start=time.perf_counter()
    stages=prime_powers(b1)
    large_primes=[p for p,_ in prime_powers(b2) if p>b1]
    result={'N':n,'B1':b1,'B2':b2,'mode':mode,'parameter':parameter,
            'stage1_prime_powers':0,'stage2_primes_tested':0,
            'stage2_primes_available':len(large_primes),'modular_multiplications':0,
            'gcd_calls':0,'factor':None,'exit':None,'batch_size':batch,
            'batch_collision_rechecks':0}
    # The discriminant gcd for Lucas is useful and establishes a unit discriminant.
    raw=parameter if mode=='minus' else parameter*parameter-4
    g=math.gcd(raw,n); result['gcd_calls']+=1
    if 1<g<n:
        result.update(factor=g,exit='parameter_gcd',seconds=time.perf_counter()-start)
        return result
    if g==n:
        result.update(exit='degenerate_parameter',seconds=time.perf_counter()-start)
        return result
    value=parameter%n
    for _,power in stages:
        value,c=(modular_pow_count(value,power,n) if mode=='minus' else lucas_v_index(value,power,n))
        result['modular_multiplications']+=c
        result['stage1_prime_powers']+=1
    g=math.gcd(value-(1 if mode=='minus' else 2),n); result['gcd_calls']+=1
    if 1<g<n:
        result.update(factor=g,exit='stage1',seconds=time.perf_counter()-start)
        return result
    if g==n:
        result.update(exit='stage1_collision',seconds=time.perf_counter()-start)
        return result
    for first in range(0,len(large_primes),batch):
        terms=[]
        product=1
        for ell in large_primes[first:first+batch]:
            v,c=(modular_pow_count(value,ell,n) if mode=='minus' else lucas_v_index(value,ell,n))
            term=(v-(1 if mode=='minus' else 2))%n
            terms.append(term)
            product=product*term%n
            result['modular_multiplications']+=c+1
            result['stage2_primes_tested']+=1
        g=math.gcd(product,n); result['gcd_calls']+=1
        if 1<g<n:
            result.update(factor=g,exit='stage2',seconds=time.perf_counter()-start)
            return result
        if g==n and len(terms)>1:
            # A product may contain both factors; check every term in that batch.
            for term in terms:
                g=math.gcd(term,n); result['gcd_calls']+=1
                result['batch_collision_rechecks']+=1
                if 1<g<n:
                    result.update(factor=g,exit='stage2_collision_recovery',seconds=time.perf_counter()-start)
                    return result
    result.update(exit='no_factor',seconds=time.perf_counter()-start)
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=607*1019)
    ap.add_argument('--b1',type=int,default=10)
    ap.add_argument('--b2',type=int,default=103)
    ap.add_argument('--batch',type=int,default=1)
    args=ap.parse_args()
    try:
        print(json.dumps([search(args.n,args.b1,args.b2,'minus',2,args.batch),search(args.n,args.b1,args.b2,'lucas',3,args.batch)],indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
