from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json
from check import min_row, from_factors


BASE = (3,5,7,11,13,17,19,23,29,31,37)
LOW = 9867
HIGH = 376038215


def primes_from(start):
    n=start+(start%2==0)
    while True:
        if all(n%d for d in range(3,isqrt(n)+1,2)):
            yield n
        n+=2


def divisors(primes):
    out=[1]
    for p in primes:
        out += [x*p for x in out]
    return sorted(out)


def net_certificate():
    values=divisors(BASE)
    assert prod(BASE)==3710369067405==LOW*HIGH
    assert len(values)==2048 and HIGH>38000*LOW
    central=[x for x in values if LOW<=x<=HIGH]
    pairs=list(zip(central,central[1:]))
    assert (central[0],central[-1])==(LOW,HIGH)
    assert all(25*b<=26*a for a,b in pairs)
    a,b=max(pairs,key=lambda xy:Fraction(xy[1],xy[0]))
    return dict(divisors=len(values),central_divisors=len(central),
                comparisons=len(pairs),worst_pair=[a,b],worst_ratio=[b,a])


def experiment(p,q,pow_q):
    n=p*q
    t=n//2
    W=99*t*t//100
    B=t*t//200
    native=Counter({p:1})+Counter({p:pow_q} if pow_q else {q:1})
    assert prod(v**e for v,e in native.items())==n
    primes=list(BASE)
    D=prod(primes)
    hi=HIGH
    nxt=primes_from(primes[-1]+1)
    while D**3<n**2:
        a=next(nxt)
        assert a*LOW<=hi
        primes.append(a)
        D*=a
        hi*=a
    assert D==LOW*hi and gcd(D,n)==1
    la=(W+n*D-1)//(n*D)
    lb=(W+B)//(n*D)
    lgen=primes_from(la)
    for ell in lgen:
        if ell>lb:return dict(n=n,permitted_interval=[la,lb],empty=True)
        if gcd(ell,n*D)==1 and (n*D*ell)%4==3:break
    k=D*ell
    w=n*k
    assert W<=w<=W+B and w%4==3
    x_candidates=divisors(primes)
    assert LOW*LOW*n<=p*p*k<=hi*hi*n and 49000**2*n<=p*p*k
    x=max(v for v in x_candidates if v*v*n<=p*p*k)
    assert 625*p*p*k<=676*n*x*x
    y,z=p*(k//x),q*x
    assert y*z==w and y+z<=2*t
    sf=Counter(primes+[ell])
    wf=native+sf
    physical=from_factors(wf)
    j,pair=min_row(physical)
    assert j<=t and set(native.keys()).isdisjoint(sf.keys())
    assert all(e==1 for e in wf.values())==(all(e==1 for e in native.values()))
    disc=isqrt(j*j-w)
    assert disc*disc==j*j-w
    gcd0=gcd(j-disc,n)
    assert 1<gcd0<n
    return dict(n=n,native_factors=dict(native),t=t,W=W,B=B,D=D,
                extra_seed_primes=primes[len(BASE):],ell=ell,ell_window=[la,lb],
                k=k,w=w,net_divisor=x,witness_from_net=[y,z],first=j,
                first_witness=pair,recovered_divisor=gcd0,full_divisor_count=2*len(physical),
                squarefree=all(e==1 for e in native.values()))


def main():
    fixtures=[]
    for floor in (700000000,10**10,10**12):
        seq=primes_from(floor);p=next(seq);q=next(seq)
        fixtures.append(experiment(p,q,0))
        if floor==10**10: fixtures.append(experiment(p,p,1))
    p=next(primes_from(10**7+1))
    fixtures.append(experiment(p,p*p,2))
    print(json.dumps(dict(protocol=sha256(Path(__file__).with_name('squarefree-net-protocol.md').read_bytes()).hexdigest(),
                          certificate=net_certificate(),fixtures=fixtures),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
