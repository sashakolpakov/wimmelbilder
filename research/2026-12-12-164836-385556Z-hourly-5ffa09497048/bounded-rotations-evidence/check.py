from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt
from random import Random
import json

from golden_rows import carrier, exact_cdf, sample


def bins(n,C,k,c,v,w,j,first,second,p):
    m=n*C
    a=p*(v+C*j)+2*w
    return (bisect_right(first,(a*k)%m)-1,bisect_right(second,((k+n*c)*a)%m)-1)


def direct(n,C,k,c,v,first,second,p):
    s,q=(p-1)//2,n//p
    counts=Counter()
    # Grade each literal winding and each (I,J), without using a shifted-intersection count.
    for i in range(s-1):
        for b in range(s):
            for j in range(q):
                counts[bins(n,C,k,c,v,i-b,j,first,second,p)]+=1
    accum=0; cdf=[]
    for a in range(len(first)-1):
        for b in range(len(second)-1):
            accum+=counts[a,b]
            cdf.append(F(accum,q*s*(s-1)))
    return cdf[:-1]


def circular(x):
    return (x+F(1,2))%1-F(1,2)


def main():
    stats=Counter()
    rng=Random(202612128)
    for n,p in [(25,5),(35,5),(49,7),(77,7),(125,5),(143,11),(175,5)]:
        C=n
        m=n*C
        first=(0,m//6,m//2,m)
        second=(0,m//3,4*m//5,m)
        for k in (1,-1,1+n):
            for v in (0,1,C//3,C//2,C-1):
                for off in (0,1):
                    c=carrier(C,off)
                    expected=direct(n,C,k,c,v,first,second,p)
                    assert exact_cdf(n,C,k,c,v,first,second,p)==expected
                    got,record=sample(n,C,k,v,first,second,offset=off,rng=rng)
                    l,r=F(record['prefix'],1<<record['bits']),F(record['prefix']+1,1<<record['bits'])
                    assert got==divmod(bisect_right(expected,l),len(second)-1)
                    assert bisect_right(expected,l)==bisect_right(expected,r)
                    stats['exact_conditional_boxes']+=len(expected)+1
                    stats['small_'+record['path']]+=1
    n=662567649291894123593736562778652219327064249535459777947332706732860013
    p=664613997892457936451903530140184963
    assert n%p==0
    m=n*n
    first=(0,m//4,3*m//4,m)
    second=(0,m//3,m//2,m)
    for j in range(8):
        v=rng.randrange(n)
        off=j%2
        got,record=sample(n,n,1,v,first,second,offset=off,rng=rng)
        assert record['path']=='public'
        assert record['divisions']<8_000_000
        l=F(record['prefix'],1<<record['bits']); r=l+F(1,1<<record['bits'])
        areas=[]
        sm=0
        for f,g in zip(first,first[1:]):
            for a,b in zip(second,second[1:]):
                sm+=(g-f)*(b-a)
                areas.append(F(sm,m*m))
        edges=areas[:-1]
        # Independent known-p certificate, not a direct large true table.
        bound=F(120*(p.bit_length()+1),p)+F(4*(2*off+1)*p,n)
        assert min(max(l-z,z-r,F(0)) for z in edges)>bound
        assert got==divmod(bisect_right(edges,l),len(second)-1)
        stats['large_public']+=1
        stats['large_total_trials']+=record['divisions']
        stats['large_max_trials']=max(stats['large_max_trials'],record['divisions'])
    fib=[1,2]
    while fib[-1]<250: fib.append(fib[-1]+fib[-2])
    for off in (0,1):
        C=n;c=carrier(C,off)
        for length in fib:
            for origin in (0,1,7,501):
                points=[(2*c*(origin+i))%C for i in range(length)]
                for numerator in range(1,16):
                    edge=numerator*C//17
                    count=sum(x<edge for x in points)
                    assert abs(F(count)-F(length*edge,C))<=8
                    stats['finite_fibonacci_blocks']+=1
    for n,p in [(25,5),(35,5),(49,7),(77,7),(125,5),
                (662567649291894123593736562778652219327064249535459777947332706732860013,
                664613997892457936451903530140184963)]:
        C=n*n
        c=carrier(C)
        m=n*C
        for draw in range(4):
            bits=0
            for j in range(1,isqrt(n).bit_length()+1):
                v=(2*C+2**j)//(2*2**j)
                i=rng.randrange((p-3)//2)
                z=rng.randrange((p-1)//2)
                a=p*(v+C*rng.randrange(n//p))+2*(i-z)
                high=8*(((1+n*c)*a)%m)//m
                higher=8*(((1+n*(c+1))*a)%m)//m
                obs=F(higher-high,8)
                candidates=(bits,bits+(1<<(j-1)))
                bits=min(candidates,key=lambda b:abs(circular(obs-F(b,1<<j))))
                stats['native_neighbor_bits']+=1
            assert bits==p
            stats['reconstructed_inputs_with_repetition']+=1
    print(json.dumps(dict(sorted(stats.items())),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
