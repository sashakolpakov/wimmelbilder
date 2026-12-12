#!/usr/bin/env python3
"""Exact finite controls; scope is frozen in protocol.md."""
from fractions import Fraction
from math import gcd, isqrt
from functools import lru_cache
import hashlib, json
from pathlib import Path

@lru_cache(maxsize=None)
def prime(n):
    assert 0 <= n < 2**64
    if n < 2:
        return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0:
            return n == p
    d=n-1; s=0
    while d%2==0:
        s+=1; d//=2
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        a%=n
        if a==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True

def first_prime(a,b):
    a=max(2,a)
    if a<=2<=b: return 2
    for x in range(a|1,b+1,2):
        if prime(x): return x
    return None

def last_prime(a,b):
    for x in range(b if b%2 else b-1,max(2,a)-1,-2):
        if prime(x): return x
    return 2 if a<=2<=b else None

def fl(x): return x.numerator//x.denominator

def ce(x): return -((-x.numerator)//x.denominator)

def divs(n):
    ans=[]
    for d in range(1,isqrt(n)+1):
        if n%d==0:
            ans.append(d)
            if d*d!=n: ans.append(n//d)
    return sorted(ans)

def intervals(v):
    if v in (5,9,15,25,35,45):
        return [(a,b) for a in range(1,v+1) for b in range(a,v+1)]
    out={(1,1),(v,v),(1,v)}|{(a,a) for a in range(1,v+1)}
    for d in divs(v):
        for a in range(max(1,d-2),min(v,d+2)+1):
            for b in range(a,min(v,d+2)+1): out.add((a,b))
    return sorted(out)

Y=2**55
r1=first_prime(Y,Y+10000); assert r1
r2=first_prime(r1+1,r1+10000); assert r2
cnt={'native_intervals':0,'prime_windows':0,'encoded_tickets':0,
     'singleton_tickets':0,'empty_native_tickets':0,'endpoint_tickets':0,
     'first_alias_range_tickets':0,'checked_native_words':0}
empty_windows=[]; digest=hashlib.sha256(); max_v=0
for v in (5,9,15,25,35,45,63,77,81,125,175,225):
    ds=divs(v); H=Y//(100*v**5)
    assert H>0
    for a,b in intervals(v):
        cnt['native_intervals']+=1
        A=Fraction(a*v-1,v); B=Fraction(b*v+1,v)
        native=sum(a<=d<=b for d in ds)
        for r in (r1,r2):
            s0=r*A*B/v; lo=ce(s0-H); hi=fl(s0)
            cnt['prime_windows']+=1
            sp=first_prime(lo,hi); sq=last_prime(lo,hi)
            if sp==r: sp=first_prime(r+1,hi)
            if sq==r: sq=last_prime(lo,r-1)
            if sp is None or sq is None:
                empty_windows.append([v,a,b,r,lo,hi]); continue
            t0=Fraction(r*(a+b),2); tl=ce(t0); tu=fl(t0+H)
            for s in sorted({sp,sq}):
                assert prime(s) and s!=r and s>v and r>v
                w=v*r*s
                wd=sorted({d*m for d in ds for m in (1,r,s,r*s)})
                assert len(wd)==4*len(ds)
                for t in sorted({tl,(tl+tu)//2,tu}):
                    assert t*t>=w and Fraction(t)>=t0 and Fraction(t)<=t0+H
                    counted=[d for d in wd if d<w//d and d+w//d<=2*t]
                    assert len(counted)==native
                    for d in counted:
                        e=w//d
                        assert (d%r==0) != (d%s==0)
                        assert (e%r==0) != (e%s==0)
                    for x in ds:
                        q=r*x*x-2*t*x+v*s
                        raw=(v*x-v*a+1)*(v*x-v*b-1)
                        assert abs(raw)>=1
                        diff=abs(v*v*q-r*raw)
                        assert 100*v*v*diff<=3*r
                        assert (q<0)==(a<=x<=b)
                        cnt['checked_native_words']+=1
                    cnt['encoded_tickets']+=1
                    cnt['singleton_tickets']+=a==b
                    cnt['empty_native_tickets']+=native==0
                    cnt['endpoint_tickets']+=(a==1 or b==v)
                    cnt['first_alias_range_tickets']+=t*t<2*w
                    digest.update(f'{v},{a},{b},{r},{s},{t},{native}\n'.encode())
assert not empty_windows, empty_windows[:3]

k=3; m=8*k+10; B0=3**m; eps=Fraction(1,256*k*2**k)
ps=[]
for i in range(1,k+1):
    e=2**i; target=4*B0**e; root=target
    for _ in range(i): root=isqrt(root)
    p=first_prime(root+1,root+100000); assert p
    assert (Fraction(p)/(1+eps))**e <= target <= (Fraction(p)/(1-eps))**e
    ps.append(p)
ratios=[Fraction(p,B0) for p in ps]
for i in range(k):
    rhs=Fraction(1)
    for q in ratios[i+1:]: rhs*=q
    assert ratios[i]>rhs
product=Fraction(1)
for q in ratios: product*=q
assert product<4
M=B0**k
for p in ps: M*=p
pads=[]; bisection_queries=0
for n in (25,35,49,125,175,391,1225):
    z=1; lg=0
    while z<2*n: z*=3; lg+=1
    S=lg+1
    if S%2==0: S+=1
    exp=S+m*k; kap=3**exp
    for p in ps: kap*=p
    assert gcd(n,kap)==1
    v=n*kap
    J=isqrt((v*17)//16); width=isqrt(J*J-v)
    lo=J-width; hi=J+width
    pd=[]
    for z in range(exp+1):
        for mask in range(2**k):
            d=3**z
            for i,p in enumerate(ps):
                if mask>>i&1: d*=p
            pd.append(d)
    pd.sort(); assert len(pd)==len(set(pd))
    nd=divs(n)
    vd=sorted(d*e for d in nd for e in pd)
    assert len(vd)==len(set(vd))
    inside=[d for d in vd if lo<=d<=hi]
    rec_lo=(v+hi-1)//hi; rec_hi=v//lo
    small=[d for d in pd if lo<=d<=hi]
    reciprocal=[d for d in pd if rec_lo<=d<=rec_hi]
    deleted=sorted(set(small+[v//d for d in reciprocal]))
    assert all(lo<=d<=hi for d in deleted)
    assert set(deleted)=={d for d in inside if gcd(d,n) in (1,n)}
    revealing=[d for d in inside if 1<gcd(d,n)<n]
    assert revealing
    assert len(small)<=12 and len(reciprocal)<=12
    gaps=[]; start=lo
    for d in deleted:
        if start<=d-1: gaps.append((start,d-1))
        start=d+1
    if start<=hi: gaps.append((start,hi))
    found=None; queries=0
    for a,b in gaps:
        queries+=1
        if not any(a<=d<=b for d in vd): continue
        while a<b:
            mid=(a+b)//2; queries+=1
            if any(a<=d<=mid for d in vd): b=mid
            else: a=mid+1
        assert v%a==0 and 1<gcd(a,n)<n
        found=gcd(a,n); break
    assert found is not None
    bisection_queries+=queries
    pads.append({'n':n,'v_bits':v.bit_length(),'S':S,'pad_divisors':len(pd),
      'native_divisors_in_interval':len(inside),'pad_words_in_interval':len(small),
      'pad_words_in_reciprocal':len(reciprocal),'deleted':len(deleted),
      'revealing':len(revealing),'gaps':len(gaps),'queries':queries,'factor':found})

out={'scope':'Exact finite encoding/deletion controls; no scalar supplier or prime-density experiment.',
 'prime_test':'deterministic seven-base Miller-Rabin, candidates strictly below 2^64',
 'Y':Y,'r':[r1,r2],'encoding':cnt,'empty_prime_windows':empty_windows,
 'encoding_digest':digest.hexdigest(),'pad':{'k':k,'B':B0,'P':ps,'fixtures':pads,
 'bisection_queries':bisection_queries},
 'protocol_sha256':hashlib.sha256(Path(__file__).with_name('protocol.md').read_bytes()).hexdigest()}
print(json.dumps(out,indent=2,sort_keys=True))
