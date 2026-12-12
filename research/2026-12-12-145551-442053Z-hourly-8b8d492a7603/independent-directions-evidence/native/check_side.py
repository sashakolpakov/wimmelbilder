from collections import Counter as Histogram
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
import argparse
import json
from side_residue import bits_at, matching_sites, exact_coin_count, sample
from shared_gap import UniformTicket, Counter


class DirectCounter:
    def image_box(self, matrix, intervals):
        # For the exercised physical boxes the first variable is z and each
        # other coordinate has a unique quotient. For frequency boxes the
        # last variable is the unique centered dot-product quotient instead.
        p = -matrix[-1][-1]
        if len(matrix) > 1 and all(row[0] == int(i==0) and
           row[1:] == [int(i==j) for j in range(1,len(matrix))]
           for i,row in enumerate(matrix[:-1])):
            rr = product(*(range(lo,hi+1) for lo,hi in intervals[:-1]))
            l,h=intervals[-1]
            return sum((sum(a*v for a,v in zip(matrix[-1][:-1],r))-l)%p <= h-l for r in rr)
        return sum(all((row[0]*z-lo)%p <= hi-lo for row,(lo,hi) in zip(matrix[1:],intervals[1:]))
                   for z in range(intervals[0][0],intervals[0][1]+1))


def known_rejection(rng,n,p,t,m,a,d,e):
    while True:
        c=rng.randrange(m)
        bits=tuple(rng.randrange(2) for _ in a)
        ticket=UniformTicket(rng,3*n.bit_length()+len(a)+8)
        z0=-((c-d)//m)
        zstop=-((c-e)//m)
        if not a:
            count=zstop-z0
        else:
            count=sum(bits_at(p,a,x)==bits and x%m==c for x in range(d,e))
        prob=Fraction(m*count,2*(e-d))
        if ticket.select([(True,prob),(False,Fraction(1))]):
            return c,bits


def run(exe, directory):
    direct=DirectCounter()
    checked=allcoins=0
    seeded=0
    small_stats=dict(blocks=0,full=0,proposals=0,baseline=0,exact=0,initial=0)
    for n in range(9,72,2):
        divisors=[r for r in range(1,n+1) if n%r==0]
        if len(divisors)<=2:
            continue
        t=isqrt(n)
        d=max(i for i in divisors if i<=t)
        e=min(i for i in divisors if i>t)
        p=7
        for m in (1,2,3,7,11):
            for a in [(),(2,),(2,6)]:
                hist=Histogram((x%m,bits_at(p,a,x)) for x in range(d,e))
                coinsum=Fraction()
                for c in range(m):
                    for bins in product(range(2),repeat=len(a)):
                        count=exact_coin_count(direct,p,a,m,c,bins,d,e)
                        assert count==hist[c,bins]
                        checked+=1
                        if e-d>=m:
                            coin=Fraction(m*count,2*(e-d))
                            assert 0<=coin<=1
                            coinsum+=coin
                if e-d>=m:
                    assert coinsum==Fraction(m,2)
                    allcoins+=1
                rng=Random(170019*n + 320*m + len(a))
                check=Random()
                check.setstate(rng.getstate())
                got=sample(direct,n,p,t,m,a,rng,small_stats)
                if m>t//2 or t-d<=m and e-t<=m:
                    x=check.randrange(d,e)
                    expect=x%m,bits_at(p,a,x)
                else:
                    expect=known_rejection(check,n,p,t,m,a,d,e)
                assert got==expect
                seeded+=1
    native=Counter(exe)
    native_ads=[]
    for start,stop in [(0,71),(14,49),(-12,6)]:
        got=matching_sites(native,71,(7,31),13,5,(0,1),start,stop)
        assert got==sum(bits_at(71,(7,31),5+13*z)==(0,1) for z in range(start,stop))
        native_ads.append(got)
    supplied=json.loads((directory/'side-input.json').read_text())
    n,m=supplied['n'],supplied['m']
    t=isqrt(n)
    big_stats=dict(blocks=0,full=0,proposals=0,baseline=0,exact=0,initial=0)
    draws=[]
    for i in range(10):
        draws.append(sample(None,n,2,t,m,(),Random(97+i),big_stats)[0])
    p,q=sorted(json.loads((directory/'side-grade.json').read_text())['factors'])
    assert p*q==n and p<t<q
    assert draws==[known_rejection(Random(97+i),n,2,t,m,(),p,q)[0] for i in range(10)]
    return dict(exhaustive_cells=checked, normalized_coins=allcoins,
                small_seeded=seeded,small_stats=small_stats,
                native_shifted_counts=native_ads, large_n_bits=n.bit_length(),
                m=m,large_residues=draws,large_stats=big_stats)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('count')
    args=parser.parse_args()
    print(json.dumps(run(args.count,Path(__file__).parent),indent=2,sort_keys=True))
