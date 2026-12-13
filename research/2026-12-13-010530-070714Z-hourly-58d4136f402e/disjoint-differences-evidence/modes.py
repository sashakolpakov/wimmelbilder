"""Independent small native CRT controls and a scalar-only decoder."""
from itertools import combinations
from fractions import Fraction as F
from collections import Counter
import json, math


def decoder(n,k,read):
    width=n.bit_length()+1
    queries=0
    maximum=0
    def cell(assign):
        nonlocal queries, maximum
        bits=list(assign)
        numerator=0
        maximum=max(maximum,len(bits))
        for size in range(len(bits)+1):
            for T in combinations(bits,size):
                mask=sum(1<<b for b in T)
                numerator+=(-1)**sum(assign[b] for b in T)*read(mask)
                queries+=1
        return round(F(k*numerator,2**len(bits)))
    assignment={}
    population=k
    splits=0
    for _ in range(k.bit_length()+1):
        candidate=assignment.copy()
        for j in range(width):
            if j in assignment:
                continue
            count=cell(assignment|{j:0})
            if count<0 or count>population:
                return None,queries,maximum,splits
            if 0<count<population:
                assignment[j]=int(count>population-count)
                population=min(count,population-count)
                splits+=1
                break
            candidate[j]=int(count==0)
        else:
            code=sum(v<<j for j,v in candidate.items())
            root=(code*n+(1<<width)-1)//(1<<width)
            g=math.gcd(root-1,n)
            return (g if 1<g<n and root*root%n==1 else None),queries,maximum,splits
    return None,queries,maximum,splits


def oracle_fixture(primes, n):
    h=len(primes)
    pts=list(range(2*h))
    assert all(math.gcd(a-b,n)==1 for a,b in combinations(pts,2))
    # Only the first two Lagrange cardinal functions contribute.
    basis=[(a,pow(math.prod(a-b for b in pts if b!=a),-1,n)) for a in (0,1)]
    L=n.bit_length()+1
    patterns=Counter()
    count=0
    radical=math.prod(primes)
    for x in range(n):
        row=[p*(int(x%p==2*i)-int(x%p==2*i+1)) for i in range(h) for p in primes]
        amps=[n*((x==2*i)-(x==2*i+1))-sum(row[i*h:i*h+h]) for i in range(h)]
        amp=math.prod(amps)
        if not amp:
            continue
        assert abs(amp)==radical
        assert sorted((x%p)//2 for p in primes)==list(range(h))
        u=sum(inv*math.prod(x-b for b in pts if b!=a) for a,inv in basis)%n
        w=(2*pow(u,n,n)-1)%n
        assert w*w%n==1 and w not in (1,n-1)
        ev=w if w%2==0 else n-w
        for root in (w,n-w):
            b=0
            for j in range(1,L+1):
                b=2*b+((root%2)^(((1<<j)*root%n)%2))
            assert b==(ev<<L)//n
            patterns[b]+=1
        count+=1
    assert count==math.factorial(h)*2**h*n//radical
    assert all(v*h%sum(patterns.values())==0 for v in patterns.values())
    runs=[]
    for direction in (-1,1):
        def read(mask):
            m=sum(v*((-1)**((mask & t).bit_count()%2)) for t,v in patterns.items())
            return F(m,sum(patterns.values()))+F(direction,8*L)
        g,queries,maxorder,splits=decoder(n,h,read)
        assert 1<g<n and n%g==0
        assert maxorder<=h.bit_length()
        runs.append((g,queries,maxorder,splits))
    assert decoder(n,h,lambda mask:F(1))[0] is None
    return dict(n=n,k=h,support=count,distinct_roots=len(patterns),runs=runs)

print(json.dumps([oracle_fixture(ps,math.prod(ps)*repeat) for ps,repeat in
     [([5,7],1),([7,11,13],1),([7,11,13],7),([11,13,17,19],1),([11,13,17,19],11)]],indent=2))
