"""Production/verifier controls with an exhaustive two-by-two birthday census."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from math import factorial, gcd, prod
from random import Random

from cross_lists import Clearance, factor_or_clear, inspect, norm, power_signed


def prime_factors(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%i for i in range(2,int(p**.5)+1))]


def native(p,a,s,t):
    if (s,t)==(0,0):
        return False
    if pow(a,(p-1)//2,p)==1:
        return s%(p-1)==t%(p-1)==0
    return (s+p*t)%(p*p-1)==0


def direct_cert(n,a,left,right,cert):
    if gcd(n,cert.scalar)!=1 or norm(cert.torus,n,a)!=1:
        return False
    for (s,t),(u,v) in product(left,right):
        de=s+t-u-v
        if de:
            if gcd(n,pow(cert.scalar,de,n)-1)!=1:
                return False
        elif s!=u:
            x,y=power_signed(cert.torus,s-u,n,a)
            if gcd(n,(x-1)**2-a*y*y)!=1:
                return False
    return True


def arithmetic():
    rng,tape=Random(1783981),Random(1783981)
    fixtures=[("empty",77,[],[(1,0)]),("identical",77,[(2,3)],[(2,3)]),
              ("nonzero_clear",77,[(1,0)],[(0,0)]),
              ("scalar_full",77,[(30,0)],[(0,0)]),
              ("torus_full",77,[(12,-12)],[(0,0)]),
              ("rect128",143,[(i*43-4100,0) for i in range(128)],
               [(j*67-4031,0) for j in range(128)])]
    for n in (35,77,143,175,455):
        for i in range(12):
            a=[(rng.randrange(-12,13),rng.randrange(-12,13)) for _ in range(8)]
            b=[(rng.randrange(-12,13),rng.randrange(-12,13)) for _ in range(8)]
            b[-2:]=[a[-1],(a[0][0]+1,a[0][1]-1)]
            fixtures.append((f"random_{n}_{i}",n,a,b))
    totals,cases=Counter(),{}
    for j,(label,n,a,b) in enumerate(fixtures):
        counters=Counter()
        result=factor_or_clear(n,2,a,b,tape,counters)
        genuine=any(native(p,2,s-u,t-v) for (s,t),(u,v) in product(a,b) for p in prime_factors(n))
        if isinstance(result,Clearance):
            assert not genuine and direct_cert(n,2,a,b,result)
            assert inspect(n,2,a,b,result) is None
            nonzero=any(u!=v for u,v in product(a,b))
            totals["nontrivial_clear"]+=nonzero
            status="clear"
        else:
            assert 1<result<n and n%result==0
            status="factor"
        if label in ("empty","identical","nonzero_clear"):
            if label=="nonzero_clear" and status=="factor":
                # Even a factor-free instance can emit an incidental gcd. Independently
                # replay a fixed valid positive certificate for this exact comparison.
                cert=Clearance(2,(1,0))
                assert direct_cert(n,2,a,b,cert) and inspect(n,2,a,b,cert) is None
                totals["fixed_nonzero_cert"]+=1
            else:
                assert status=="clear"
        totals.update(counters)
        totals["graded_native"]+=genuine
        if j<6:
            cases[label]={"status":status,"value":([result.scalar,*result.torus] if status=="clear" else result),
                          "work":dict(counters)}
    return {"fixtures":len(fixtures),"counts":dict(totals),"hand":cases}


def census():
    # The multinomial multiplicity enumerates all ordered dice, including repeats.
    hist={}
    for faces in combinations_with_replacement(range(4),3):
        hist[faces]=factorial(3)//prod(factorial(k) for k in Counter(faces).values())
    counts=Counter()
    for (xs,nx),(ys,ny) in product(hist.items(),repeat=2):
        bs=[F(max(Counter(i%3 for i in z).values()),3) for z in (xs,ys)]
        for o in (0,1):
            def hit(a,b):
                return int(o+a-b!=0 and (o+a-b)%3==0)
            delta=F(sum(hit(a,b) for a,b in product(xs,ys)),9)
            raw=[sum(hit(x,y) for x in (x1,x2) for y in (y1,y2))
                 for x1,x2,y1,y2 in product(xs,xs,ys,ys)]
            mean=F(sum(raw),81)
            second=F(sum(v*v for v in raw),81)
            prob=F(sum(bool(v) for v in raw),81)
            assert mean==4*delta
            upper=16*delta**2+4*delta+8*delta*sum(bs)
            assert second<=upper and mean**2<=prob*second
            counts["ordered_patterns"]+=nx*ny
            counts["positive_hit"]+=int(delta>0)*nx*ny
            counts["two_by_two_tuples"]+=81*nx*ny
    return dict(counts)


if __name__=="__main__":
    print(json.dumps({"arithmetic":arithmetic(),"birthday":census()},indent=2,sort_keys=True))
