#!/usr/bin/env python3
"""CRT reconstruction of an exact correlation: no free modular-coordinate oracle."""
import argparse
import json
import math
import time


def first_primes_until(bound):
    if bound<2:raise ValueError('bound must be >= 2')
    product=1
    primes=[]
    x=2
    while product<=bound:
        if all(x%p for p in primes if p*p<=x):
            primes.append(x)
            product*=x
        x+=1
    return primes,product


def reconstruct(residues,moduli):
    value=0; product=1
    for residue,m in zip(residues,moduli):
        value+=product*(((residue-value)*pow(product,-1,m))%m)
        product*=m
    return value,product


def calculate(n,mode='shared'):
    if n<3 or n%2==0 or n>1000000 or mode not in ('shared','independent'):
        raise ValueError('odd N in 3..1000000 and valid mode required')
    t=time.perf_counter()
    primes,M=first_primes_until(n)
    coords=[0]*len(primes)
    samples=gcd_calls=updates=0
    if mode=='shared':
        for x in range(n):
            samples+=1; gcd_calls+=1
            if math.gcd(x,n)!=1: continue
            gcd_calls+=1
            if math.gcd(x+1,n)!=1:continue
            for i,mod in enumerate(primes):
                coords[i]=(coords[i]+1)%mod; updates+=1
    else:
        for i,mod in enumerate(primes):
            for x in range(n):
                samples+=1; gcd_calls+=1
                if math.gcd(x,n)!=1:continue
                gcd_calls+=1
                if math.gcd(x+1,n)!=1:continue
                coords[i]=(coords[i]+1)%mod; updates+=1
    value,product=reconstruct(coords,primes)
    assert product==M and value<=n
    return {'N':n,'mode':mode,'coordinates':len(primes),'moduli':primes,
            'residues':coords,'coordinate_product':M,'reconstructed_C1':value,
            'samples':samples,'gcd_calls':gcd_calls,'modular_updates':updates,
            'seconds':time.perf_counter()-t,
            'note':'each coordinate is computed by enumeration; no oracle or speedup'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    args=ap.parse_args()
    try:
        print(json.dumps([calculate(args.n,'shared'),calculate(args.n,'independent')],indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
