from collections import Counter
from itertools import product
from math import gcd
from random import Random
import json
from flint import arb,ctx,fmpz
from soft import circle,tree,sample,distribution,Ticket,native_path


def direct(P,c,depth,rule):
    s=(P-1)//2
    out=[arb(0) for _ in range(1<<depth)]
    angles={}
    for w in range(1-s,s-1):
        v=(-2*pow(P,-1,c)*w)%c
        for j,path in enumerate(product((0,1),repeat=depth)):
            m=arb(s+w if w<0 else s-1-w)/(s*(s-1))
            for i,bit in enumerate(path):
                a,sine=rule(path[:i])
                key=a*v%c
                if key not in angles:
                    angles[key]=circle(key,c)
                val=angles[key].imag if sine else angles[key].real
                m*=((1+val) if bit else (1-val))/2
            out[j]+=m
    return out


def test():
    ctx.prec=512
    rng=Random(20261212)
    points=0
    stats=Counter()
    for n,p,c in [(25,5,251),(35,5,127),(49,7,521),(77,7,617),(125,5,1009),(143,11,769),(385,5,2311)]:
        assert fmpz(c).is_prime()
        def rule(path):
            if len(path)==0:
                return n,False
            if len(path)==1:
                return (n if path[0] else -2*c+1),True
            return (-c//7+3 if path==(1,0) else n+path[-1]),path[0]!=path[-1]
        leaves=tree(c,3,rule)
        for P in (p,n):
            m=distribution(P,c,leaves)
            d=direct(P,c,3,rule)
            for x,y in zip(m,d):
                assert x.overlaps(y) and (x-y).abs_upper()<arb(2)**-140
                points+=1
        for k in range(8):
            seed=rng.getrandbits(64)
            got,record=sample(n,c,3,rule,seed)
            stats[record['exit']]+=1
            if got[0]=='factor':
                assert 1<got[1]<n and n%got[1]==0
            else:
                t=Ticket(seed,2*n.bit_length()+3+20)
                assert got[1]==native_path(p,c,leaves,t)
        ctx.prec=512
    # Target both a proper nontrivial gcd exit and a large true public clearance.
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    c=(1<<521)-1
    assert fmpz(c).is_prime()
    def planted(path):
        return (p if not path else 1),bool(path)
    a,exit1=sample(n,c,2,planted,1)
    assert a[0]=='factor' and n%a[1]==0
    def public(path):
        if not path:
            return n,True
        return (n*7 if path[0] else int(c//11)),False
    seed=183445
    b,exit2=sample(n,c,2,public,seed)
    assert exit2['exit']=='clear'
    leaves=tree(c,2,public)
    assert b[1]==native_path(p,c,leaves,Ticket(seed,2*n.bit_length()+22))
    return dict(small_probabilities=points,small_exits=stats,large_bits=n.bit_length(),large_planted=exit1,
                large_public=exit2,large_decoded=b[1])


if __name__=='__main__':
    print(json.dumps(test(),indent=2))
