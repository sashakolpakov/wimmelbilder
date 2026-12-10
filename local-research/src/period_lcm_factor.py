#!/usr/bin/env python3
"""Pollard p-1 stage 1: aggregate order periods via lcm(1,...,B)."""
import argparse
import json
import math
import time


def prime_powers(bound):
    if bound<2 or bound>1_000_000:
        raise ValueError('bound must be in 2..1000000')
    is_prime=bytearray(b'\x01')*(bound+1)
    is_prime[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(bound)+1):
        if is_prime[p]:
            is_prime[p*p:bound+1:p]=b'\x00'*(((bound-p*p)//p)+1)
    powers=[]
    for p in range(2,bound+1):
        if is_prime[p]:
            power=p
            while power<=bound//p: power*=p
            powers.append((p,power))
    return powers


def modular_pow_count(base,exponent,n):
    result=1
    count=0
    while exponent:
        if exponent&1:
            result=result*base%n
            count+=1
        exponent//=2
        if exponent:
            base=base*base%n
            count+=1
    return result,count


def search(n,bound,base=2,checkpoint=False):
    if n<4 or base<2:
        raise ValueError('N >= 4 and base >= 2 required')
    start=time.perf_counter()
    powers=prime_powers(bound)
    gcd_calls=1
    g=math.gcd(base,n)
    out={'N':n,'bound':bound,'base':base,'checkpoint':checkpoint,
         'factor':None,'exit':None,'gcd_calls':gcd_calls,'modular_multiplications':0,
         'prime_powers_available':len(powers),'prime_powers_processed':0}
    if 1<g<n:
        out.update(factor=g,exit='base_gcd',seconds=time.perf_counter()-start)
        return out
    if g==n:
        out.update(exit='base_multiple_of_N',seconds=time.perf_counter()-start)
        return out
    x=base%n
    for p,power in powers:
        x,c=modular_pow_count(x,power,n)
        out['modular_multiplications']+=c
        out['prime_powers_processed']+=1
        if checkpoint:
            out['gcd_calls']+=1
            g=math.gcd(x-1,n)
            if 1<g<n:
                out.update(factor=g,exit='checkpoint',seconds=time.perf_counter()-start)
                return out
            if g==n:
                out.update(exit='both_or_all_factors_collide',seconds=time.perf_counter()-start)
                return out
    if not checkpoint:
        out['gcd_calls']+=1
        g=math.gcd(x-1,n)
        if 1<g<n:
            out.update(factor=g,exit='final')
        elif g==n:
            out['exit']='both_or_all_factors_collide'
        else:
            out['exit']='no_factor_at_bound'
    else:
        out['exit']='no_factor_at_bound'
    out['seconds']=time.perf_counter()-start
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--bounds',type=int,nargs='+',default=[3,5,10,16,25,100])
    ap.add_argument('--base',type=int,default=2)
    args=ap.parse_args()
    try:
        print(json.dumps([search(args.n,b,args.base,c) for b in args.bounds for c in (False,True)],indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
