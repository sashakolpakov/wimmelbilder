"""Unconditional shared physical-rank changes. Pads preserve the least native prime."""
from fractions import Fraction
from math import gcd,isqrt,lcm
from random import SystemRandom

def physical_marks(n,p,terms):
    q=n//p
    return [(m,t,c,m*(n-c*q)) for m,t,c in terms]

def component(mesh,rate,p,c,t,winding):
    # The interval selected by (winding + z)/rate has exact integer endpoints
    # on the common mesh. The caller samples the half-open interval.
    scale=mesh//(p*rate)
    left,right=(0,c*t) if t>0 else (p+c*t,p)
    return scale*(p*winding+left),scale*(p*winding+right)

def evaluate(mesh,index,marks,p):
    output=[]
    overlap=0
    for m,t,c,rate in marks:
        residual=index*rate%mesh
        change=(p*residual+(p-c)*t*mesh)//(mesh*p)
        output.append(change%m)
        overlap+=change!=t
    return tuple(output),overlap

def sample(n,pads,shifts,rng=None):
    """Return the differences modulo each pad, interleaved by site c=1,3."""
    if n<25 or gcd(n,6)!=1 or len(pads)!=len(shifts) or any(m<1 for m in pads):
        raise ValueError("composite n coprime to 6 and valid preserving pads required")
    rng=rng or SystemRandom()
    terms=[(m,t,c) for m,t in zip(pads,shifts) for c in (1,3)]
    baseline=tuple(t%m for m,t,_ in terms)
    weight=sum(c*abs(t) for _,t,c in terms)
    if not weight:
        return baseline,'constant'
    bits=n.bit_length()+2
    prefix=rng.getrandbits(bits)
    stop=min(isqrt(n),weight*(1<<bits)//prefix) if prefix else isqrt(n)
    for p in range(5,stop+1):
        if n%p==0:
            break
    else:
        return baseline,'clear'
    if p>weight:
        while prefix*p<weight*(1<<bits)<(prefix+1)*p:
            prefix=2*prefix+rng.getrandbits(1)
            bits+=1
        if prefix*p>=weight*(1<<bits):
            return baseline,'clear'
    marks=physical_marks(n,p,terms)
    mesh=lcm(*(p*rate for _,_,_,rate in marks))
    if p<=weight:
        return evaluate(mesh,rng.randrange(mesh),marks,p)[0],'direct'
    choice=rng.randrange(weight)
    for m,t,c,rate in marks:
        edge_weight=c*abs(t)
        if choice<edge_weight:
            break
        choice-=edge_weight
    low,high=component(mesh,rate,p,c,t,rng.randrange(rate))
    output,overlap=evaluate(mesh,rng.randrange(low,high),marks,p)
    if rng.randrange(overlap):
        return baseline,'overlap_rejection'
    return output,'kept'
