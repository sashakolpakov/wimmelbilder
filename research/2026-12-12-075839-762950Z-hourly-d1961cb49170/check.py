"""Finite Jacobi means, certified endpoint calibration, and a factored-ticket demonstration."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt, log, pi, sqrt
from random import Random
import json


def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def jacobi(a,n):
    a%=n
    sign=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                sign=-sign
        a,n=n,a
        if a%4==n%4==3:
            sign=-sign
        a%=n
    return sign if n==1 else 0


def factors(n):
    ans={}
    d=2
    while d*d<=n:
        while n%d==0:
            ans[d]=ans.get(d,0)+1
            n//=d
        d+=1
    if n>1:
        ans[n]=1
    return ans


def phi_ratio(n):
    v=F(1)
    for d in factors(n):
        v*=F(d-1,d)
    return v


def row_check(N):
    Q=8*N;J=32*N;X=isqrt(N);p=min(factors(N))
    pool=[s for s in range(Q+1,2*Q) if prime(s)]
    increments={};model={}
    for x in range(1,X+1,2):
        m=x//gcd(x,Q)
        residues=[jacobi(a,x) for a in range(x)]
        full=0
        for s in pool:
            r=pow(s,-1,Q)
            cycle=[residues[(s*(r+Q*j))%x] for j in range(m)]
            subtotal=(J//m)*sum(cycle)+sum(cycle[:J%m])
            if N==25:
                assert subtotal==sum(jacobi(s*(r+Q*j),x) for j in range(J))
            full+=subtotal
        increments[x]=F(full,J*len(pool))
        expected=F(1)
        for l,e in factors(x).items():
            if N%l:
                expected*=0 if e%2 else F(l-1,l)
        model[x]=expected
    u=v=base=F(0);maxerr=F(0);maxbefore=F(0);minafter=None
    at={}
    for y in range(1,X+1):
        if y%2:
            u+=increments[y];v+=model[y]
            a=isqrt(y)
            if a*a==y:
                base+=phi_ratio(a)
        err=abs(u-v);bound=F(((y+1)//2)**2,J)
        assert err<=bound
        maxerr=max(maxerr,err)
        if y<p:
            assert v==base
            maxbefore=max(maxbefore,abs(u-base))
        else:
            assert v-base>=1
            minafter=u-base if minafter is None else min(minafter,u-base)
        if y in (p-1,p,X):
            at[str(y)]=str(u-base)
    return dict(N=N,prime=p,accepted_prime_count=len(pool),prefixes=X,
                corrected_prefixes=at, max_abs_error=float(maxerr),
                max_before=float(maxbefore),min_after=float(minafter),
                square_25_surplus=str(model[25]-phi_ratio(5)) if 25<=X else None)


def atan_bounds(q):
    a=sum(((-1)**i*F(1,(2*i+1)*q**(2*i+1)) for i in range(40)),F(0))
    return a,a+F(1,81*q**81)


def mu_sieve(n):
    mu=[1]*(n+1)
    primes=bytearray(b'\1')*(n+1)
    for p in range(2,n+1):
        if primes[p]:
            for i in range(p,n+1,p):
                mu[i]*=-1
            if p*p<=n:
                primes[p*p::p]=b'\0'*((n-p*p)//p+1)
                for i in range(p*p,n+1,p*p):
                    mu[i]=0
    return mu


@lru_cache(maxsize=None)
def ticket_prime(n):
    return prime(n)


def factored_ticket(D,rng):
    bound=2*D-1;trials=0
    while True:
        trials+=1;s=bound;k=1;fac={}
        while True:
            s=rng.randint(1,s)
            if s==1 or k>bound:
                break
            if ticket_prime(s):
                k*=s;fac[s]=fac.get(s,0)+1
        if D<=k<=bound and rng.randrange(bound)<k:
            return k,fac,trials


def baseline_check(A,mu,pi_lo,pi_hi):
    B=(64*A).bit_length()
    M=2**B-1
    main_lo=4*A/pi_hi**2;main_hi=4*A/pi_lo**2
    assert main_hi-main_lo<F(1,2**100)
    scale=1<<70;phys=0
    for a in range(1,A+1,2):
        f=phi_ratio(a)
        phys+=scale*f.numerator//f.denominator
    raw_lo,raw_hi=F(phys,scale),F(phys+(A+1)//2,scale)
    corr=0
    for d in range(1,M+1,2):
        delta=2*d*((A//d+1)//2)-A
        assert abs(delta)<=d
        corr+=(mu[d]*delta*scale)//(2*d*d)
    calc_lo,calc_hi=main_lo+F(corr,scale),main_hi+F(corr+(M+1)//2,scale)
    worst=max(abs(calc_lo-raw_hi),abs(calc_hi-raw_lo))
    assert worst<=F(A,2*M)
    record=dict(A=A,M=M,endpoint_effect=float((raw_lo+raw_hi-main_lo-main_hi)/2),
                cutoff_error_bound=float(F(A,2*M)),certified_cutoff_error_upper=float(worst))
    if A==10007:
        rng=Random(20261212);samples=8192;acc=0.;proposals=0
        for _ in range(samples):
            D=1<<rng.randrange(B)
            d,fs,tickets=factored_ticket(D,rng);proposals+=tickets
            sign=0 if (d%2==0 or any(e>1 for e in fs.values())) else (-1)**len(fs)
            assert sign==(mu[d] if d%2 else 0)
            delta=2*d*((A//d+1)//2)-A
            acc+=B*D*sign*delta/(2*d*d)
        val=float((main_lo+main_hi)/2)+acc/samples
        record['tickets']=dict(samples=samples,raw_proposals=proposals,
                observed_abs_error=abs(val-float((raw_lo+raw_hi)/2)),
                absolute_95pct_budget=B*sqrt(log(40)/(2*samples))+float(F(A,2*M)))
    return record


if __name__=='__main__':
    a,b=atan_bounds(5);c,d=atan_bounds(239)
    pi_lo,pi_hi=16*a-4*d,16*b-4*c
    mu=mu_sieve(2**(64*10007).bit_length()-1)
    rows=[row_check(n) for n in (25,625,655,3127)]
    calibration=[baseline_check(n,mu,pi_lo,pi_hi) for n in (257,4096,10007)]
    print(json.dumps(dict(rows=rows,calibration=calibration),indent=2,sort_keys=True))
