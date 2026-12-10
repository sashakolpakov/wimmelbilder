#!/usr/bin/env python3
"""Public Jacobi-minus-one quadratic correlation factor identity."""
import argparse
import json
import math
import random
import time


def jacobi(a,n):
    if n<=0 or n%2==0:
        raise ValueError('Jacobi modulus must be positive and odd')
    a%=n
    sign=1
    while a:
        while not a&1:
            a//=2
            if n%8 in (3,5): sign=-sign
        a,n=n,a
        if a%4==3 and n%4==3: sign=-sign
        a%=n
    return sign if n==1 else 0


def direct_count(n,a):
    return sum(math.gcd((x*x-a)%n,n)==1 for x in range(n))


def select_a(n, limit):
    """Search low a with gcd accounting; bounded search is not guaranteed."""
    gcd_calls=0
    jacobi_calls=0
    for a in range(2,limit+2):
        g=math.gcd(a,n)
        gcd_calls+=1
        if 1<g<n: return {'a':a,'factor':g,'selection_gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls}
        if g==1:
            jacobi_calls+=1
            if jacobi(a,n)==-1:
                return {'a':a,'factor':None,'selection_gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls}
    return {'a':None,'factor':None,'selection_gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls}


def random_factor_search(n, seed, max_selections, max_samples):
    """Use public random Jacobi selection and return any proper gcd immediately."""
    if n < 9 or n % 2 == 0 or max_selections < 1 or max_samples < 1:
        raise ValueError('odd N >= 9 and positive limits required')
    start=time.perf_counter()
    rng=random.Random(seed)
    gcd_calls=jacobi_calls=0
    selected=None
    for attempt in range(1,max_selections+1):
        a=rng.randrange(1,n)
        g=math.gcd(a,n)
        gcd_calls+=1
        if 1<g<n:
            return {'factor':g,'exit':'selection_factor','selections':attempt,
                    'samples':0,'gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls,
                    'seconds':time.perf_counter()-start}
        if g==1:
            jacobi_calls+=1
            if jacobi(a,n)==-1:
                selected=a
                break
    if selected is None:
        return {'factor':None,'exit':'selection_cap','selections':max_selections,
                'samples':0,'gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls,
                'seconds':time.perf_counter()-start}
    for sample in range(1,max_samples+1):
        x=rng.randrange(n)
        g=math.gcd((x*x-selected)%n,n)
        gcd_calls+=1
        if 1<g<n:
            return {'factor':g,'exit':'sample_factor','selections':attempt,'a':selected,
                    'samples':sample,'gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls,
                    'seconds':time.perf_counter()-start}
    return {'factor':None,'exit':'sample_cap','selections':attempt,'a':selected,
            'samples':max_samples,'gcd_calls':gcd_calls,'jacobi_calls':jacobi_calls,
            'seconds':time.perf_counter()-start}


def run(n,max_n=1_000_000,limit=1000):
    if n<9 or n%2==0 or max_n<1 or limit<1:
        raise ValueError('odd N >= 9 and positive limits required')
    start=time.perf_counter()
    selection=select_a(n,limit)
    result={'N':n,'selection':selection,'assumption':'N is a product of two distinct odd primes'}
    if selection['factor']:
        result['exit']='factor_in_selection'
    elif selection['a'] is None:
        result['exit']='no_jacobi_minus_one_found_within_limit'
    elif n>max_n:
        result['exit']='direct_count_skipped'
    else:
        a=selection['a']
        c=direct_count(n,a)
        # For Jacobi=-1 on an odd semiprime, exactly one factor sees two roots.
        candidate=(n-c)//2 if (n-c)%2==0 else None
        valid=candidate is not None and 1<candidate<n and n%candidate==0
        result.update({'exit':'direct_count','a':a,'jacobi':jacobi(a,n),
                       'count':c,'samples':n,'candidate':candidate,'factor_verified':valid})
    result['seconds']=time.perf_counter()-start
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--max-n',type=int,default=1_000_000)
    ap.add_argument('--selection-limit',type=int,default=1000)
    args=ap.parse_args()
    try:
        print(json.dumps(run(args.n,args.max_n,args.selection_limit),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
