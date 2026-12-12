"""Finite census for an input-polynomial menu of candidate exponents."""
import json
from collections import Counter
from math import gcd, isqrt

BASES=[(1,),(-1,1),(1,1),(-1,0,1),(-30,30)]
MENU=[tuple(2*t*a for a in f) for t in (1,3,7) for f in BASES]


def prime_powers(n):
    factors=[]
    d=2
    while d*d<=n:
        if n%d==0:
            power=1
            while n%d==0:
                power*=d
                n//=d
            factors.append((d,power))
        d+=1
    if n>1:
        factors.append((n,n))
    return factors


def horner(f,z,mod):
    value=0
    for c in reversed(f):
        value=(value*z+c)%mod
    return value


def census(x):
    primes=[i for i in range(x,2*x+1) if all(i%v for v in range(2,isqrt(i)+1))]
    facts={p:prime_powers(p-1) for p in primes}
    row=[0]*len(MENU)
    pairs=least=both_either=0
    steps=Counter()
    for j,p in enumerate(primes):
        large=max(v for v,_ in facts[p])
        for q in primes[j:]:
            native=p*q
            least_flag=either_flag=False
            pairs+=1
            for i,f in enumerate(MENU):
                e=sum(c*native**j for j,c in enumerate(f))
                hp=e%(p-1)==0
                hq=e%(q-1)==0
                for a,hit in ((p,hp),(q,hq)):
                    crt=all(horner(f,native,power)==0 for _,power in facts[a])
                    assert crt==hit
                if hp:
                    if large<=11:
                        key="smooth"
                    elif all(c%large==0 for c in f):
                        key="content"
                    else:
                        assert horner(f,q,large)==0
                        key="root"
                    steps[key]+=1
                row[i]+=hp
                least_flag|=hp
                either_flag|=(hp or hq)
            least+=least_flag
            both_either+=either_flag
    return {"X":x,"primes":len(primes),"pairs":pairs,"least_hits_by_exponent":row,
            "pairs_with_least_hit":least,"pairs_with_either_hit":both_either,
            "least_hit_witnesses_at_B_11":dict(steps),
            "direct_vs_crt_checks":2*pairs*len(MENU)}


print(json.dumps([census(x) for x in (128,512,2048)], indent=2, sort_keys=True))
