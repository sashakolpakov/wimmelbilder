"""Registered direct local-marginal grades, including prime powers and dense boxes."""
import itertools
import json
import random
from collections import Counter
from fractions import Fraction as Q
from math import prod
from box import draw, geometry, row_terms


def factors(n):
    primes=[]
    for r in range(2,n+1):
        if n%r==0:
            primes.append(r)
            while n%r==0:
                n//=r
        if n==1:
            break
    return primes


def one_axis():
    cells=0
    for n in (9,15,25,27,35,45,63,75,105):
        for h in range(1,n):
            var=Q(h*(n-h),n*n)
            for r in factors(n):
                row=[Q(sum(t<h for t in range(i,n,r)),n//r) for i in range(r)]
                loss=sum((v-Q(h,n))**2 for v in row)/r
                assert loss==Q((h%r)*(r-h%r),n*n)
                assert loss<=Q(r-1,n-1)*var
                cells+=1
    return cells


def grid(n, lengths):
    primes, d=factors(n),len(lengths)
    alpha=Q(prod(lengths),n**d)
    V=alpha*(1-alpha)
    row_counts={r:Counter() for r in primes}
    for x in itertools.product(*(range(h) for h in lengths)):
        for r in primes:
            row_counts[r][tuple(t%r for t in x)]+=1
    rowsquares={r:Q(0) for r in primes}
    total=0
    stages=0
    for x in itertools.product(range(n), repeat=d):
        rows=[Q(row_counts[r][tuple(t%r for t in x)], (n//r)**d) for r in primes]
        inside=all(t<h for t,h in zip(x,lengths))
        v=int(inside)-sum(rows)+(len(primes)-1)*alpha
        assert geometry(n,primes,lengths,x)==(alpha,inside,rows,v)
        total+=v*v
        for dense in ([True] if alpha>Q(1,2) else [False]):
            for r,y in zip(primes,rows):
                rowsquares[r]+=(1-y if dense else y)**2
        R=2
        while sum(p>R for p in primes)>=2:
            lower=max(Q(0),abs(int(inside)-alpha)-Q(2*d,R))
            assert lower**2<=v*v and lower**2<=(int(inside)-alpha)**2
            stages+=1
            R*=2
    for r in primes:
        _, terms=row_terms(n,r,lengths,alpha>Q(1,2))
        assert sum(u[0] for u in terms)==rowsquares[r]/(n**d)
    eta=sum(Q(r-1,n-1) for r in primes)
    assert total/(n**d)>=V*(1-eta)>=V/2
    return {"n":n,"sides":lengths,"sites":n**d,"positive_row_squares":len(primes),
            "clear_grid":stages,"slack_ratio":str(total/(n**d)/V)}


def streams():
    rng=random.Random(202612130021)
    out=[]
    for n,primes in ((3*101*103,(3,101,103)),(7*101**2,(7,101)),(3*1009*1013,(3,1009,1013))):
        for lengths in ((2,n-2,n-3),(n-1,n-2,n-3),(n//2,n//3,n//5)):
            clear=after=rep=proposals=0
            for _ in range(8):
                x, sign, (branch,known,tries,_)=draw(n,lengths,rng)
                _,_,_,amplitude=geometry(n,primes,lengths,x)
                assert sign==(int(amplitude>0)-int(amplitude<0))!=0
                if branch=="clear":
                    clear+=1
                    after+=known>0
                else:
                    rep+=1
                    proposals+=tries
            out.append({"n":n,"sides":lengths,"clear":clear,"clear_after_discovery":after,
                        "repairs":rep,"repair_proposals":proposals})
    return out


fixtures=((9,(1,8)),(15,(2,3)),(15,(14,14)),(21,(18,19)),(25,(24,24)),
          (35,(2,33)),(45,(41,44)),(63,(3,62)),(75,(73,74)),(105,(1,104)))
print(json.dumps({"single_prime_comparisons":one_axis(),
                  "two_axis_forward":[grid(n,h) for n,h in fixtures],
                  "three_axis_draws":streams()},sort_keys=True,indent=2))
