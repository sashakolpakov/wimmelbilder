"""Finite integer checks. Run python3 -B check.py."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
import json


def factor(x):
    f = []
    d = 2
    while d*d <= x:
        e = 0
        while x % d == 0:
            x //= d
            e += 1
        if e:
            f.append((d,e))
        d += 1
    if x > 1:
        f.append((x,1))
    return f


def divisors(x):
    ds=[1]
    for p,e in factor(x):
        ds=[p**i*d for i in range(e+1) for d in ds]
    return sorted(ds)


def ceiling_root(x):
    return isqrt(x-1)+1


def weighted_recover(n,F,Y):
    radius = isqrt((9*F*F)//n)
    for a in range(1,3*Y+1):
        for b in range(1,3*Y+1):
            if gcd(a,b)>1:
                continue
            first=ceiling_root(4*a*b*n)
            for T in range(first,first+radius+1):
                disc=T*T-4*a*b*n
                root=isqrt(disc)
                if root*root!=disc:
                    continue
                for top in (T+root,T-root):
                    if top%(2*a)==0:
                        x=top//(2*a)
                        if 1<x<n and n%x==0:
                            return x
    return None


def run():
    pads=sorted({3**a*r for a in (1,2,5,8) for r in (1,5,7,11,13,35)}
                |{5**a*r for a in (2,5,7) for r in (1,3,9,21)})
    results=[]
    for X in (64,128):
        primes=[p for p in range(X+1,2*X+1) if factor(p)==[(p,1)]]
        for F in (1,9,64):
            counts=Counter()
            covered={}
            for K in pads:
                r,a=max(factor(K),key=lambda s:s[0]**s[1])
                P=r**a
                R=K//P
                selected=[]
                for c in divisors(R):
                    eligible=[r**j*c for j in range(a+1) if K<=2*(r**j*c)**2<=6*K]
                    assert len(eligible)<=1
                    selected.extend(eligible)
                counts['eligible_fixed_ratios']+=len(selected)
                for p,q in combinations(primes,2):
                    direct={d for d in divisors(K) if (p*d-q*(K//d))**2<=4*P*F}
                    assert direct=={d for d in selected if (p*d-q*(K//d))**2<=4*P*F}
                    if K==9 and (p-q)**2<=4*F:
                        assert 3 in direct
                        counts['near_diagonal']+=1
                    if not direct:
                        continue
                    n=p*q
                    covered[n]=min(R,covered.get(n,R))
                    for d in direct:
                        e=K//d
                        ratio=Fraction(d,e)
                        aa,bb=ratio.numerator,ratio.denominator
                        assert max(aa,bb)<=3*R
                        T=aa*p+bb*q
                        first=ceiling_root(4*aa*bb*n)
                        radius=isqrt((9*F**2)//n)
                        assert first<=T<=first+radius
                        # Exact radical inequality: T sqrt(n) - 2 n sqrt(a b) <= 3F.
                        lhs=T*T*n+4*n*n*aa*bb-9*F*F
                        assert lhs<=0 or lhs*lhs<=16*T*T*n**3*aa*bb
                        assert (T*T-4*aa*bb*n)==(aa*p-bb*q)**2
                        counts['useful_allocations']+=1
            for n,Y in covered.items():
                x=weighted_recover(n,F,Y)
                assert x is not None and n%x==0
            results.append(dict(X=X,F=F,prime_pairs=len(primes)*(len(primes)-1)//2,
                                recovered=len(covered),**counts))
    return {'distinct_pads':len(pads),'cases':results}


print(json.dumps(run(),sort_keys=True,indent=2))
