#!/usr/bin/env python3
"""Recomputable certificates for a single Pollard p-1 period test."""
import argparse
import json
import math
import time
from period_lcm_factor import prime_powers,modular_pow_count


def produce(n,bound,base):
    if n<4 or base<1:
        raise ValueError('N >= 4 and base >= 1 required')
    start=time.perf_counter()
    powers=prime_powers(bound)
    base_gcd=math.gcd(base,n)
    x=base%n
    mult=0
    for _,power in powers:
        x,c=modular_pow_count(x,power,n)
        mult+=c
    g=math.gcd(x-1,n)
    if 1<base_gcd<n:
        classification='base_reveals_factor'
    elif base_gcd==n:
        classification='base_not_a_unit'
    else:
        classification='no_prime_order_divides_M' if g==1 else ('all_factors_divide_residue' if g==n else 'proper_factor')
    return {'N':n,'bound':bound,'base':base,'base_gcd':base_gcd,'residue':x,'gcd':g,'classification':classification,
            'prime_powers':len(powers),'modular_multiplications':mult,
            'seconds':time.perf_counter()-start}


def verify(cert):
    # Recompute the claimed value rather than trusting supplied metadata.
    expected=produce(int(cert['N']),int(cert['bound']),int(cert['base']))
    keys=('N','bound','base','base_gcd','residue','gcd','classification','prime_powers','modular_multiplications')
    return all(cert.get(k)==expected[k] for k in keys)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--bound',type=int,default=10)
    ap.add_argument('--base',type=int,default=2)
    args=ap.parse_args()
    try:
        cert=produce(args.n,args.bound,args.base)
        print(json.dumps({'certificate':cert,'independently_recomputed_valid':verify(cert)},indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
