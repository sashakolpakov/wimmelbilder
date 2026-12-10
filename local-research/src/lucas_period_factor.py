#!/usr/bin/env python3
"""Toy Williams p+1 period aggregation via Lucas V sequences, Q=1."""
import argparse
import json
import math
import time
from period_lcm_factor import prime_powers
from quadratic_residue_correlation import jacobi


def lucas_v_index(P,k,n):
    """Return V_k(P,1) mod n by doubling, with modular multiplication count."""
    if n<2 or k<0:
        raise ValueError('N >= 2 and k >= 0 required')
    v,w=2%n,P%n
    mult=0
    for bit in bin(k)[2:]:
        even=(v*v-2)%n
        odd=(v*w-P)%n
        nxt=(w*w-2)%n
        mult+=3
        v,w=(even,odd) if bit=='0' else (odd,nxt)
    return v,mult


def search(n,bound,P=3,checkpoint=True):
    if n<5 or n%2==0:
        raise ValueError('N must be odd and >= 5')
    start=time.perf_counter()
    powers=prime_powers(bound)
    d=(P*P-4)%n
    g=math.gcd(d,n)
    out={'N':n,'bound':bound,'P':P,'discriminant_mod_N':d,
         'factor':None,'exit':None,'gcd_calls':1,'jacobi_calls':0,
         'modular_multiplications':0,'prime_powers_available':len(powers),
         'prime_powers_processed':0,'checkpoint':checkpoint}
    if 1<g<n:
        out.update(factor=g,exit='discriminant_factor',seconds=time.perf_counter()-start)
        return out
    if g==n:
        out.update(exit='zero_discriminant',seconds=time.perf_counter()-start)
        return out
    out['jacobi_symbol']=jacobi(d,n)
    out['jacobi_calls']=1
    v=P%n
    for p,power in powers:
        v,c=lucas_v_index(v,power,n)
        out['modular_multiplications']+=c
        out['prime_powers_processed']+=1
        if checkpoint:
            out['gcd_calls']+=1
            g=math.gcd(v-2,n)
            if 1<g<n:
                out.update(factor=g,exit='checkpoint',seconds=time.perf_counter()-start)
                return out
            if g==n:
                out.update(exit='both_or_all_factors_collide',seconds=time.perf_counter()-start)
                return out
    if not checkpoint:
        out['gcd_calls']+=1
        g=math.gcd(v-2,n)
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
    ap.add_argument('--bounds',type=int,nargs='+',default=[10,16,19,25,100])
    ap.add_argument('--P',type=int,default=3)
    args=ap.parse_args()
    try:
        print(json.dumps([search(args.n,b,args.P,c) for b in args.bounds for c in (False,True)],indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
