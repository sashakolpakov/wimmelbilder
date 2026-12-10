#!/usr/bin/env python3
"""Exhaustive small-semiprime consistency audit, not a scaling experiment."""
import collections
import json
from distributed_gcd_sampling import prime
from period_stage2 import search as stage2
from elliptic_curve_factor import search as affine
from montgomery_ecm import search as montgomery
from polynomial_block_factor import search as polynomial
from quadratic_residue_correlation import jacobi,direct_count
from factor_sum_residue_sieve import sieve as sum_sieve, direct as sum_direct, interval


def main():
    primes=[p for p in range(3,101,2) if prime(p)]
    cases=[(p,q) for i,p in enumerate(primes) for q in primes[i+1:]]
    counters=collections.Counter()
    for p,q in cases:
        n=p*q
        for mode,parameter in (('minus',2),('lucas',3)):
            one=stage2(n,5,31,mode,parameter,1)
            batch=stage2(n,5,31,mode,parameter,16)
            if bool(one['factor'])!=bool(batch['factor']):
                raise AssertionError(('batch mismatch',n,mode,one,batch))
            for result in (one,batch):
                if result['factor'] is not None:
                    assert 1<result['factor']<n and n%result['factor']==0
            counters[mode+'_factor']+=bool(one['factor'])
        for name,method in (('affine',affine),('montgomery',montgomery)):
            result=method(n,15,3,100+n)
            if result['factor'] is not None:
                assert 1<result['factor']<n and n%result['factor']==0
                counters[name+'_factor']+=1
        result=polynomial(n)
        assert result['verified'] and n%result['factor']==0
        counters['polynomial_verified']+=1
        lo,hi=interval(n)
        if lo<=p+q<hi:
            for name,method in (('crt_sum',sum_sieve),('direct_sum',sum_direct)):
                result=method(n)
                assert result['factor'] is not None and n%result['factor']==0
                counters[name+'_verified']+=1
        # All public Jacobi=-1 values on very small inputs yield the correlation identity.
        if n<300:
            for a in range(2,n):
                if jacobi(a,n)==-1:
                    c=direct_count(n,a)
                    candidate=(n-c)//2
                    assert candidate in (p,q)
                    counters['quadratic_identities']+=1
    print(json.dumps({'prime_range':'odd primes <=100','semiprimes':len(cases),
                      'counts':dict(counters),'batch_boolean_agreement':True,
                      'note':'finite exhaustive audit; no general complexity claim'},indent=2))


if __name__=='__main__':main()
