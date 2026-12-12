"""Exact finite order-two laws and log-Walsh identities, with no numerical logs."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd,prod,isqrt
import json


def factors(n):
    m=n; out={}
    for p in range(2,isqrt(n)+1):
        while m%p==0:
            out[p]=out.get(p,0)+1;m//=p
    if m>1:out[m]=1
    return out


def chi(x,p):
    return 0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1)


def phi(n):
    return prod((p-1)*p**(e-1) for p,e in factors(n).items())


def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]


def mob(n):
    f=factors(n)
    return 0 if any(e>1 for e in f.values()) else (-1)**len(f)


def ram(c,x):
    return sum(d*mob(c//d) for d in divisors(gcd(c,x)))


def a(p,s):
    return Q(p+(p-1)*s,p+s)


def bfac(p,s):
    return Q(p-s,p+s)


def zero(n,b):
    return prod((e+1)*a(p,chi(b,p)) for p,e in factors(n).items())/n


def harmonic(n,c,b):
    val=Q(1)
    for p,j in factors(c).items():
        s=chi(b,p)
        val *= 1-Q(p-2,p-1)*bfac(p,s) if j==1 else a(p,s)/phi(p**j)
    return val


def representative(n,signs):
    ps=list(factors(n))
    return next(v for v in range(1,n) if gcd(v,n)==1 and [chi(v,p) for p in ps]==signs)


def check_modulus(n):
    f=factors(n); units=[i for i in range(1,n) if gcd(i,n)==1]
    rows=[];div=divisors(n)
    for signs in product((-1,1),repeat=len(f)):
        b=representative(n,list(signs))
        left=[prod(1+chi(x,p) for p in f) for x in range(n)]
        right=[prod(1+chi(x,p)*s for p,s in zip(f,signs)) for x in range(n)]
        hist=[0]*n
        for u in units:
            v=u*u%n
            for linear in range(n):
                i=u*(u+linear)%n;j=v*(v+linear)%n
                hist[(i-j)%n] += sum(left[(i+e)%n]*right[(j+e)%n] for e in range(n))
        total=sum(hist)
        law=[Q(x,total) for x in hist]
        all_local=[]
        for p,e in f.items():
            pe=p**e; us=[u for u in range(1,pe) if u%p]
            entries=[]
            for z in range(pe):
                base=sum(Q(g,pe) for u in us if z%(g:=gcd(u-1,pe))==0)/len(us)
                entries.append(base*(a(p,chi(b,p)) if z%p==0 else bfac(p,chi(b,p))))
            all_local.append(entries)
        assert all(x==prod(t[i%len(t)] for t in all_local) for i,x in enumerate(law))
        assert law[0]==zero(n,b)
        unit=prod(Q(p-2,p-1)*bfac(p,chi(b,p)) for p in f)/n
        assert all(law[i]==unit for i in units)
        fourier=[]
        for c in div:
            value=sum(w*ram(c,x) for x,w in enumerate(law))/phi(c)
            assert value==harmonic(n,c,b)
            fourier.append(str(value))
        rows.append(dict(b=b,zero=str(law[0]),unit=str(unit),harmonics=fourier))
    answer=n*zero(n*n,1)/harmonic(n*n,n*n,1)
    assert answer==prod(2*e+1 for e in f.values())*phi(n)
    return dict(n=n,states=len(rows)*len(units)*n*n,conductors=div,sign_rows=rows,
                squared_modulus_integer=answer.numerator)


def walsh(n,variant):
    ps=list(factors(n))
    tags=list(range(1,len(ps)+1))
    if variant=='shared':tags[-1]=tags[0]
    if variant=='zero':tags[0]=0
    masks=[representative(n,[(-1)**((v>>j)&1) for v in tags]) for j in range(3)]
    slots=0
    for shifts in product((-1,1),repeat=len(ps)):
        t=representative(n,list(shifts))
        mass=[zero(n,t*prod(masks[j] for j in range(3) if (z>>j)&1)%n) for z in range(8)]
        for v in range(1,8):
            out=prod(x**((-1)**((v&z).bit_count())) for z,x in enumerate(mass))
            predicted=prod((a(p,1)/a(p,-1))**(4*s)
                           for p,h,s in zip(ps,tags,shifts) if h==v)
            assert out==predicted
            ix=[p for p,h in zip(ps,tags) if h==v]
            if len(ix)==1:
                score=max(out,1/out)
                recovered=[p for p in range(3,n+1,2)
                           if (a(p,1)/a(p,-1))**4==score]
                assert recovered==ix
            slots+=1
    return dict(n=n,variant=variant,tags=tags,shifted_walsh_slots=slots)


if __name__=='__main__':
    rows=[check_modulus(n) for n in (9,15,25,27,35,45,77,105)]
    scans=[walsh(n,v) for n in (45,105,385) for v in ('distinct','shared','zero')]
    print(json.dumps(dict(laws=rows,walsh=scans,total_base_states=sum(r['states'] for r in rows),
                          total_slots=sum(t['shifted_walsh_slots'] for t in scans)),
                     indent=2,sort_keys=True))
