"""Finite public congruence-constrained search for smooth quadratic-sieve values."""
import argparse
import heapq
import json
import math
import time
from .large_prime_qs import sieve


def scan(n,B=31,span=2000,conditioned=False,needed=2):
    if n<9 or n%2==0 or B<19 or span<1 or needed<1 or needed>4:
        raise ValueError('odd N >=9, B>=19, span>=1, needed 1..4 required')
    starttime=time.perf_counter();flags=sieve(B)
    primes=[p for p in range(2,B+1) if flags[p]]
    root=math.isqrt(n)
    if root*root==n:raise ValueError('N must not be a perfect square')
    lo=root+1;hi=lo+span
    tested_roots=0;chosen=[];crt_merges=0;period=1;classes=[0]
    if conditioned:
        for p in primes:
            if p==2:continue
            g=math.gcd(n,p)
            if 1<g<n:
                return {'N':n,'conditioned':True,'exit':'small_factor','factor':g,
                        'seconds':time.perf_counter()-starttime}
            roots=[]
            for r in range(p):
                tested_roots+=1
                if (r*r-n)%p==0:roots.append(r)
            if not roots:continue
            inv=pow(period,-1,p)
            merged=[]
            for a in classes:
                for r in roots:
                    merged.append(a+period*((r-a)*inv%p));crt_merges+=1
            classes=merged;period*=p;chosen.append(p)
            if len(chosen)==needed:break
        if len(chosen)<needed:
            return {'N':n,'conditioned':True,'exit':'modulus_cap','tested_roots':tested_roots,
                    'seconds':time.perf_counter()-starttime}
        ranges=[]
        for a in classes:
            first=a+period*((lo-a+period-1)//period)
            if first<hi:ranges.append(range(first,hi,period))
        candidates=heapq.merge(*ranges)
    else:
        candidates=range(lo,hi)
    count=smooth=divisions=0;factor_hits=0
    for x in candidates:
        count+=1
        g=math.gcd(x,n)
        if 1<g<n:factor_hits+=1
        rem=x*x-n
        for p in primes:
            while True:
                divisions+=1
                if rem%p:break
                rem//=p
        if rem==1:smooth+=1
    return {'N':n,'B':B,'span':span,'conditioned':conditioned,'exit':'completed',
            'search_interval':[lo,hi],'chosen_moduli':chosen,'crt_period':period,
            'crt_classes':len(classes),'tested_root_residues':tested_roots,'crt_merges':crt_merges,
            'candidates_tested':count,'gcd_calls':count,'factor_hits':factor_hits,
            'trial_remainder_tests':divisions,'smooth_values':smooth,
            'smooth_per_candidate':smooth/count if count else None,
            'smooth_per_integer_in_span':smooth/span,
            'seconds_including_setup_and_rejections':time.perf_counter()-starttime}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=1009*1901)
    ap.add_argument('--B',type=int,default=31)
    ap.add_argument('--span',type=int,default=2000)
    args=ap.parse_args()
    try:print(json.dumps([scan(args.n,args.B,args.span,False),scan(args.n,args.B,args.span,True)],indent=2))
    except ValueError as exc:ap.error(str(exc))


if __name__=='__main__':main()
