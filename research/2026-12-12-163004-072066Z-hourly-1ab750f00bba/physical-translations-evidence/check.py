from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt
import json

def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))

def frac(z): return z - z.__floor__()
def raw(x,n,p,m,c):
    return (m*(n-c*(n//p))*x).__floor__()%m

def check(n,p,shifts):
    q=n//p
    s=(p-1)//2
    ps=[j for j in range(isqrt(n)+1,isqrt(n)+100) if prime(j)] if n!=47**3 else [53,59,61]
    assert len(ps)>=3
    marks=[(m,t,c) for m,t in zip(ps,shifts) for c in (1,3)]
    tot=sum(c*abs(t) for m,t,c in marks)
    cuts={F(0),F(1)}
    for m,t,c in marks:
        rate=m*((p-c)//2)
        for d in range(rate):
            cuts.add(F(d,rate))
            cuts.add((F(d,rate)+F(c*t,p*rate))%1)
    cuts=sorted(cuts)
    law=Counter()
    envelope=Counter()
    event_mass=Counter()
    pooled=Counter()
    overlap=0
    reference=tuple(t%m for m,t,c in marks)
    for l,h in zip(cuts,cuts[1:]):
        V=(l+h)/2
        U=V/(2*q)
        mass=h-l
        marks_out=[]
        events=[]
        for i,(m,t,c) in enumerate(marks):
            mrate=m*((p-c)//2)
            phase=frac(mrate*V)
            unrounded=(phase+t-F(c*t,p)).__floor__()
            marks_out.append(unrounded%m)
            assert unrounded%m==(raw(U+F(t,m*n),n,p,m,c)-raw(U,n,p,m,c))%m
            if unrounded!=t:
                events.append(i)
                event_mass[i]+=mass
        key=tuple(marks_out)
        law[key]+=mass
        if tot<p and events:
            k=len(events)
            overlap+=k>1
            for i in events:
                m,t,c=marks[i]
                # Raw law from weighted single-event conditional proposals.
                w=F(c*abs(t),p)
                proposal=F(tot,p)*F(c*abs(t),tot)*(mass/w)
                pooled[key]+=proposal
                envelope[key]+=proposal/k
                envelope[reference]+=proposal*(1-F(1,k))
    assert sum(law.values())==1
    if tot<p:
        assert all(event_mass[i]==F(c*abs(t),p) for i,(m,t,c) in enumerate(marks))
        envelope[reference]+=1-F(tot,p)
        assert law==envelope and overlap>0
        assert sum(pooled.values())==F(tot,p)
    return dict(n=n,shifts=shifts,atoms=len(cuts)-1,patterns=len(law),paid_repair_test=tot<p,overlapping_atoms=overlap)

def decode(n,p):
    lo,hi=2,isqrt(n)
    steps=0
    while lo<hi:
        b=(lo+hi)//2
        v=n*n//(b+1)+1
        assert F(1,b+1)<F(v,n*n)<F(v+1,n*n)<F(1,b)
        bits=set()
        for f in [F(v,n*n),F(v+1,n*n)]:
            x=f/n
            U=x/(n-n//p)
            assert (n**3*x).__floor__() in (v,v+1)
            bits.add(raw(U+F(1,n*n),n,p,n,1))
        assert bits=={int(p>b)}
        if bits.pop():
            lo=b+1
        else:
            hi=b
        steps+=1
    assert lo==p
    return steps

rows=[]
recovered=[]
for n,p in [(25,5),(77,7),(29*31,29),(37*41,37),(43*47,43),(47**3,47)]:
    for shifts in [[1,-1,2],[-1,1,-1]]:
        rows.append(check(n,p,shifts))
    recovered.append((n,decode(n,p)))
print(json.dumps(dict(rows=rows,recovered=recovered),sort_keys=True,indent=2))
