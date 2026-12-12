"""Second-site differences at several physical shifts, given a rational first angle."""
from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt
from random import SystemRandom

def cell(p, m, t, x):
    """For p greater than the carry envelope, return the admitted cyclic grid indices."""
    s=(p-1)//2
    z=m*(s-1)*x
    base=z.__floor__()
    phase=z-base
    multiplier=m*(s-1)%s
    if gcd(multiplier,s)!=1:
        raise ValueError("pad must preserve the least native prime")
    if t>0:
        a,b=F(0),F(3*t,p)
    else:
        a,b=1+F(3*t,p),F(1)
    lo=max(0,(s*a-phase).__ceil__())
    hi=min(s,(s*b-phase).__ceil__())
    return lo,hi,base,pow(multiplier,-1,s)

def raw_increments(p,pads,shifts,x,j):
    s=(p-1)//2
    V=(F(j)+x)/s
    out=[]
    for m,t in zip(pads,shifts):
        z=m*(s-1)*V
        out.append(((z+t-F(3*t,p)).__floor__()-z.__floor__())%m)
    return tuple(out)

def result(n,pads,shifts,x,rng=None):
    """n composite, coprime to 6; each pad preserves its least prime."""
    rng=rng or SystemRandom()
    x=F(x)
    if n<25 or gcd(n,6)!=1 or not 0<=x<1 or len(pads)!=len(shifts) or any(m<1 for m in pads):
        raise ValueError("input outside the stated domain")
    stats=Counter()
    active=[j for j,t in enumerate(shifts) if t]
    baseline=tuple(t%m for t,m in zip(shifts,pads))
    if not active:
        return baseline,stats
    weights=[3*abs(shifts[j])+3 for j in active]
    total=sum(weights)
    root=isqrt(n)
    # Uniform Z is needed only to bitlen(n)+O(1) initially. A dyadic
    # interval conservatively bounds the search on either possible endpoint.
    bits=n.bit_length()+2
    prefix=rng.getrandbits(bits)
    upper=root if prefix==0 else min(root,(total*(1<<bits))//prefix)
    for p in range(5,upper+1):
        stats['tests']+=1
        if n%p==0:
            break
    else:
        stats['clear']+=1
        return baseline,stats
    s=(p-1)//2
    if p<=total:
        stats['direct']+=1
        return raw_increments(p,pads,shifts,x,rng.randrange(s)),stats
    # Finish that same uniform comparison, including the single uncertain cell.
    while prefix*p<total*(1<<bits)<(prefix+1)*p:
        prefix=2*prefix+rng.getrandbits(1)
        bits+=1
    if prefix*p>=total*(1<<bits):
        stats['clear_after_scan']+=1
        return baseline,stats
    stats['proposal']+=1
    ticket=rng.randrange(total)
    for pos,weight in zip(active,weights):
        if ticket<weight:
            break
        ticket-=weight
    lo,hi,base,inverse=cell(p,pads[pos],shifts[pos],x)
    amount=max(0,hi-lo)
    assert p*amount<=weight*s
    if rng.randrange(weight*s)>=p*amount:
        return baseline,stats
    j=(rng.randrange(lo,hi)-base)*inverse%s
    output=raw_increments(p,pads,shifts,x,j)
    # Count unrounded carries, including a carry hidden by modulus one.
    V=(F(j)+x)/s
    count=sum((m*(s-1)*V+t-F(3*t,p)).__floor__()-(m*(s-1)*V).__floor__()!=t
              for m,t in zip(pads,shifts))
    assert count>=1
    if rng.randrange(count):
        return baseline,stats
    stats['retained']+=1
    return output,stats
