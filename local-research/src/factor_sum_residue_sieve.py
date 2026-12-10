#!/usr/bin/env python3
"""Small exact CRT sieve for even candidate factor sums, with full accounting."""
import argparse
import heapq
import json
import math
import time
from distributed_gcd_sampling import prime


def verify_sum(n,s):
    disc=s*s-4*n
    if disc < 0: return None
    root=math.isqrt(disc)
    if root*root!=disc or (s-root)%2: return None
    p=(s-root)//2
    return p if 1<p<n and n%p==0 else None


def interval(n):
    root=math.isqrt(n)
    if root*root<n: root+=1
    return 2*root,3*root+1


def sieve(n, primes=(3,5,7,11,13,17,19)):
    if n<9 or n%2==0:
        raise ValueError('N must be odd and >= 9')
    start=time.perf_counter()
    lo,hi=interval(n)
    if hi-lo>2_000_000:
        raise ValueError('toy implementation limits candidate interval to 2000000')
    modulus=1
    residues=[0]
    local=[]
    inverse_tests=0
    merge_pairs=0
    for ell in primes:
        if ell==2 or not prime(ell) or modulus%ell==0:
            raise ValueError('sieve primes must be distinct odd primes')
        if math.gcd(n,ell)>1:
            return {'N':n,'factor':ell if ell<n else None,'exit':'small_factor',
                    'seconds':time.perf_counter()-start,'sieve_primes':local}
        if modulus*ell>hi-lo:
            break
        allowed=sorted({(u+n*pow(u,-1,ell))%ell for u in range(1,ell)})
        inverse_tests+=ell-1
        inv=pow(modulus,-1,ell)
        merged=[]
        for a in residues:
            for b in allowed:
                merged.append(a+modulus*(((b-a)*inv)%ell))
                merge_pairs+=1
        residues=merged
        modulus*=ell
        local.append({'prime':ell,'allowed':len(allowed)})
    checks=0
    factor=None
    matching=0
    ranges=[]
    for a in residues:
        first=a+modulus*((lo-a+modulus-1)//modulus)
        if first%2: first+=modulus
        if first<hi:
            ranges.append(range(first,hi,2*modulus))
    # Comparable to direct Fermat scanning: both visit sums in ascending order.
    for s in heapq.merge(*ranges):
        matching+=1
        checks+=1
        candidate=verify_sum(n,s)
        if candidate is not None:
            factor=candidate
            break
    return {'N':n,'interval':[lo,hi],'sieve_primes':local,'modulus':modulus,
            'residue_classes_constructed':len(residues),'inverse_evaluations':inverse_tests,
            'crt_merge_pairs':merge_pairs,'candidate_square_tests_until_stop':checks,
            'nonempty_progressions':len(ranges), 'candidate_order':'ascending',
            'candidate_visits_until_stop':matching,'factor':factor,
            'seconds':time.perf_counter()-start,
            'coverage_note':'only factorizations with p+q inside the interval are guaranteed'}


def direct(n):
    lo,hi=interval(n)
    start=time.perf_counter()
    checks=0
    for s in range(lo+(lo%2),hi,2):
        checks+=1
        f=verify_sum(n,s)
        if f:
            return {'factor':f,'square_tests':checks,'seconds':time.perf_counter()-start}
    return {'factor':None,'square_tests':checks,'seconds':time.perf_counter()-start}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=1009*1901)
    args=ap.parse_args()
    try:
        print(json.dumps({'crt_sieve':sieve(args.n),'direct_sum_scan':direct(args.n)},indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__ == '__main__':
    main()
