from itertools import combinations
from math import gcd
from collections import Counter
import json
import numpy as np
from shell import mixed,true_sites


def primes(n):
    out=[]
    for r in range(2,n+1):
        if n%r==0:
            out.append(r)
            while n%r==0:n//=r
        if n==1:break
    return out


def signed_mark(x,k,d=None):
    return int((x==k) if d is None else (x-k)%d==0)-int((x==k+1) if d is None else (x-k-1)%d==0)


def run(n):
    ps=primes(n)
    N=lambda j,k: n*signed_mark(j,k)-sum(p*signed_mark(j,k,p) for p in ps)
    raw=[N(j,0)*N(j,2) for j in range(n)]
    contributions=np.zeros(n,dtype=int)
    spectral=np.zeros(n)
    gcds=Counter()
    norm_factor=sum(p*q for p,q in combinations(ps,2))
    occupied=set()
    for p,q in combinations(ps,2):
        m=p*q
        coeff=[p*q*(signed_mark(j,0,p)*signed_mark(j,2,q)+signed_mark(j,0,q)*signed_mark(j,2,p)) for j in range(n)]
        assert sum(c*c for c in coeff)==8*n*m
        contributions+=np.asarray(coeff)
        local=np.zeros(m)
        for x,s in true_sites(m,mixed(p,q)):local[x]=s
        local_law=abs(np.fft.ifft(local))**2*m/8
        for h in range(m):
            if gcd(h,m)>1:
                assert local_law[h]<1e-15
            else:
                t=(n//m)*h
                assert t not in occupied and gcd(n,t)==n//m
                occupied.add(t)
                gcds[gcd(n,t)]+=1
                spectral[t]+=m*local_law[h]/norm_factor
    assert raw==contributions.tolist()
    assert sum(k*k for k in raw)==8*n*norm_factor
    if norm_factor:
        pdf=abs(np.fft.ifft(raw))**2/(8*norm_factor)
        assert max(abs(pdf-spectral))<1e-8 and abs(sum(pdf)-1)<1e-8
        assert all(pdf[t]>0 for t in occupied)
        assert all(pdf[t]<1e-15 for t in set(range(n))-occupied)
        if not (len(ps)==2 and ps[0]*ps[1]==n):
            assert all(1<g<n for g in gcds)
    return dict(n=n,prime_bases=ps,signed_sites=sum(v!=0 for v in raw),spectral_sites=len(occupied),gcd_counts=dict(gcds),e2=norm_factor)


if __name__=='__main__':
    print(json.dumps([run(n) for n in (25,49,77,175,245,539,385,1001,5005)],indent=2,sort_keys=True))
