from collections import Counter
from fractions import Fraction as F
from math import isqrt,lcm
from random import Random
import json
from joint_shifts import sample,physical_marks,component

def getpads(n,p):
    if n==47**3:
        return [53,59,61]
    return [v for v in range(isqrt(n)+1,isqrt(n)+100) if all(v%d for d in range(2,isqrt(v)+1))][:3]

def support(p,pads,shifts):
    cuts={F(0),F(1)}
    marks=[(m,t,c,m*((p-c)//2)) for m,t in zip(pads,shifts) for c in (1,3)]
    for m,t,c,rate in marks:
        for k in range(rate):
            cuts.add(F(k,rate))
            cuts.add((F(k,rate)+F(c*t,p*rate))%1)
    cuts=sorted(cuts)
    outcomes=set()
    for a,b in zip(cuts,cuts[1:]):
        v=(a+b)/2
        outcomes.add(tuple(((r*v+t-F(c*t,p)).__floor__()-(r*v).__floor__())%m for m,t,c,r in marks))
    return outcomes

stats=Counter()
for n,p in [(25,5),(77,7),(29*31,29),(37*41,37),(43*47,43),(47**3,47)]:
    pads=getpads(n,p)
    for shifts in [(1,-1,2),(-1,1,-1)]:
        for ms in ([pads,[1,*pads[1:]]] if n in (37*41,47**3) else [pads]):
            ok=support(p,ms,shifts)
            rng=Random(n+100*sum(shifts)+sum(ms))
            for _ in range(64):
                out,state=sample(n,ms,shifts,rng)
                assert out in ok
                stats[state]+=1
                stats['calls']+=1
            stats['fixtures']+=1

n,p=29*31,29
for shifts in [(1,-1,2),(-1,1,-1)]:
    ms=getpads(n,p)
    marks=physical_marks(n,p,[(m,t,c) for m,t in zip(ms,shifts) for c in (1,3)])
    mesh=lcm(*(p*r for _,_,_,r in marks))
    for m,t,c,r in marks:
        for k in [0,r-1]:
            lo,hi=component(mesh,r,p,c,t,k)
            a,b=(F(0),F(c*t,p)) if t>0 else (1+F(c*t,p),F(1))
            assert F(lo,mesh)==(k+a)/r and F(hi,mesh)==(k+b)/r
            for pos in [lo,hi-1]:
                z=(F(pos*r,mesh))%1
                assert a<=z<b
            stats['component_intervals']+=1
for pads,ts in [([],[]),([53,59],[0,0])]:
    out,state=sample(n,pads,ts)
    assert out==(0,)*(2*len(ts)) and state=='constant'
    stats['constants']+=1
print(json.dumps(dict(stats),sort_keys=True,indent=2))
