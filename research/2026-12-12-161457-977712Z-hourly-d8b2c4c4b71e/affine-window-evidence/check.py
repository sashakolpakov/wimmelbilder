from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt
from random import Random
import json

from affine_sites import cdf, count_below, floor_sum, sample, weights


def ceil(x):
    return -((-x.numerator)//x.denominator)


def nextprime(x):
    t=x+1
    while t<2 or any(t%d==0 for d in range(2,isqrt(t)+1)):
        t+=1
    return t


def aperture(n,m,j):
    h=F(1,2**j)
    return ceil(m*(h-h/(8*n))),ceil(m*(h+h/(8*n)))


def graded_large(p,m,a,b,lo,hi,cuts):
    # The same independent progression method grades the medium input.
    # Aggregate equal differences independently using a literal (I,B) census.
    ws=Counter(i-z for i in range((p-3)//2) for z in range((p-1)//2))
    s=(p-1)//2
    h=(a+b)*s-b
    k=a+3*b
    inv=pow(p,-1,m)
    out=[0]*len(cuts)
    for w,mult in ws.items():
        for d in range(min(p,hi-lo)):
            start=lo+d
            count=(hi-1-start)//p+1
            v=inv*(k*w+h*start)%m
            for t in range((v+(count-1)*h)//m+1):
                lower=max(0,-((v-t*m)//h))
                for j,c in enumerate(cuts):
                    upper=min(count,-((v-t*m-c)//h))
                    out[j]+=mult*max(0,upper-lower)
    return [F(v,(hi-lo)*s*(s-1)) for v in out]


def main():
    stats=Counter()
    for n,p in [(25,5),(35,5),(49,7),(77,7),(125,5),(143,11),(175,5),(245,5),(385,5)]:
        q=n//p
        s=(p-1)//2
        m=nextprime(256*n*n)
        seen=Counter()
        if n in (25,35):
            for v in range(m*s*(s-1)):
                x=v//(s-1)%m
                y=v//s%m
                A=(3*x-y)%m
                B=n*(x-y)%m
                w=(x+s*(y-x))%m
                if 2*w>m:
                    w-=m
                assert B==(q*(A-2*w))%m
                assert ((n+m)*x-n*y)%m==B
                seen[A,w]+=1
                stats['literal_rank_atoms']+=1
        recovered=1
        for j in range(2,n.bit_length()+1):
            h=F(1,2**j)
            lo,hi=aperture(n,m,j)
            nearest=(2*m+2**j)//(2*2**j)
            assert lo<=nearest<hi and F(hi-lo,m)>=F(31,32)*h/(4*n)
            bit=(q>>(j-1))%2
            reports=set()
            for A in range(lo,hi):
                for w,mult in weights(p):
                    B=q*(A-2*w)%m
                    reports.add(int(2*B>=m))
                    if seen:
                        assert seen[A,w]==mult
                    stats['admitted_weighted_support_checks']+=1
                    if A==nearest:
                        stats['singleton_weighted_support_checks']+=1
            assert reports=={bit}
            recovered+=next(iter(reports))<<(j-1)
            stats['bit_windows']+=1
        assert recovered==q and n//recovered==p
        stats['inputs_reconstructed_from_reference_reports']+=1
        for a,b in [(-2,1),(1,2),(4,-1),(-1,-2),(n+m,-n)]:
            k=a+3*b
            if gcd(k,n)!=1: continue
            rate=(a+b)*s-b
            for c in [F(0),F(1,7),F(2,9),F(1,2)]:
                vals=sorted((rate*(i+c)/p)%1 for i in range(p))
                assert len(set(vals))==p
                for t in [F(1,3),F(1,2),F(13,17)]:
                    exact=sum(v<t for v in vals)
                    assert exact==ceil(p*t-rate*c)-ceil(-rate*c)
                    stats['continuous_coprime_counts']+=1
    for n,p in [(25,5),(35,5)]:
        m=nextprime(n**5)
        lo,hi=aperture(n,m,3)
        for a,b in [(-2,1),(1,2),(4,-1),(-1,-2)]:
            if gcd(a+3*b,n)!=1: continue
            cuts=(1,m//3,m//2,m-1)
            result=cdf(p,m,a,b,lo,hi,cuts)
            sigma=(a+b)*(p-1)//2-b
            inv=pow(p,-1,m)
            totals=[0]*len(cuts)
            for i in range((p-3)//2):
                for z in range((p-1)//2):
                    w=i-z
                    for A in range(lo,hi):
                        y=inv*((a+3*b)*w+sigma*A)%m
                        for j,c in enumerate(cuts):
                            totals[j]+=y<c
            assert result==[F(v,(hi-lo)*((p-3)//2)*((p-1)//2)) for v in totals]
            for c,value in zip(cuts,result):
                assert abs(value-F(c,m))<=F(5,p)+F(4*(abs(a)+abs(b)),m)+F(24,hi-lo)
                stats['native_oversampling_cdf_checks']+=1

    for m in range(2,12):
        for b in range(-3,4):
            for a in range(-5,6):
                for l in (1,4,8):
                    assert floor_sum(l,m,a,b)==sum((a*j+b)//m for j in range(l))
                    for cut in (0,1,m//2,m):
                        assert count_below(3,3+l,m,a,b,cut)==sum((a*j+b)%m<cut for j in range(3,3+l))
                        stats['small_modular_range_counts']+=1

    p,n,m=101,101*103,2**127-1
    state=4
    for _ in range(125):
        state=(state*state-2)%m
    assert state==0
    lo,hi=aperture(n,m,4)
    cuts=(m//3,2*m//3)
    actual=graded_large(p,m,1,2,lo,hi,cuts)
    assert actual==cdf(p,m,1,2,lo,hi,cuts)
    rng=Random(202612125)
    for _ in range(96):
        label,t=sample(n,m,1,2,lo,hi,cuts,rng)
        l,r=F(t['prefix'],2**t['bits']),F(t['prefix']+1,2**t['bits'])
        assert bisect_right(actual,l)==bisect_right(actual,r)==label
        stats['physical_exact_repair' if t['repair'] else 'physical_public_clear']+=1
    print(json.dumps(dict(sorted(stats.items())),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
