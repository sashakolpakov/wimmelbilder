"""Exact convergent test and a finite balanced-prime conductor-sign census."""
from collections import Counter
from math import gcd,isqrt,prod
import json


def witness(N,Z,t):
    assert Z>0 and isqrt(Z)**2!=Z and gcd(Z,N)==1 and t*t%N==Z%N
    s=isqrt(Z);a=-t;b=N
    # Convergents to (sqrt(Z)-t)/N start from 0/1, 1/0.
    prev_r,prev_n,r,n=0,1,1,0
    for step in range(4*N.bit_length()+8):
        u=((s if b>0 else s+1)+a)//b
        a=u*b-a
        assert (Z-a*a)%b==0
        b=(Z-a*a)//b
        prev_r,r=r,u*r+prev_r
        prev_n,n=n,u*n+prev_n
        if n*n<N:continue
        g=gcd(n,N)
        if g==N:continue
        if g>1:return 'factor',g
        m=t*n+N*r; k=(m*m-Z*n*n)//N
        assert k*N==m*m-Z*n*n and (max(abs(k)-1,0))**2<=4*Z
        assert gcd(m,n)==1 and m*pow(n,-1,N)%N==t
        return 'witness',abs(k)
    raise AssertionError('convergent stopping bound')


def isprime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


def census():
    counts=Counter()
    mmax=0
    for N in [15,21,33,35,45,55,77,99,119,143]:
        for t in range(1,N):
            if gcd(t,N)!=1:continue
            for lift in (0,1,37):
                Z=t*t%N+lift*N
                if isqrt(Z)**2==Z:continue
                kind,res=witness(N,Z,t)
                counts[kind]+=1
                if kind=='witness':mmax=max(mmax,res)
    helper=[3,5,7,11,13,17,19]
    f=prod(helper)
    primes=[p for p in range(2*f+1,2*f+20001) if p%8==1 and isprime(p)][:24]
    assert len(primes)==24
    nr=0;total=0
    for i,p in enumerate(primes):
        for q in primes[i+1:]:
            N=p*q
            assert 2*f*f<N
            permitted=any(all((k*N)%l==0 or pow(k*N,(l-1)//2,l)==1 for l in helper) for k in (-3,-2,-1,1,2,3))
            nr+=not permitted;total+=1
    return dict(convergent_searches=dict(counts),largest_returned_abs_k=mmax,
        conductor=f,helper_primes=helper,native_prime_sample=primes,balanced_pairs=total,
        pairs_with_every_abs_k_through_3_excluded=nr,
        scope='The finite exclusion uses only necessary residue tests; each prime pair is distinct and both primes are 1 modulo 8.')


if __name__=='__main__':
    print(json.dumps(census(),indent=2))
