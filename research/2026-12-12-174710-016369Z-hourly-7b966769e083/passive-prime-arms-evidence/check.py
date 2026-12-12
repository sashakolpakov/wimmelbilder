"""Finite physical source, blind prime-arm decoder, and sector TV counts."""
from fractions import Fraction
from math import ceil, gcd, isqrt, pi
from random import Random
from flint import fmpz
import json
import numpy as np


def prime_after(n):
    k=n+1+(n%2==1)
    while not fmpz(k).is_prime():
        k+=2
    return k


def recover(n,arms,residues):
    x,P=0,1
    for ell,r in zip(arms,residues,strict=True):
        x+=P*(((r-x)*pow(P,-1,ell))%ell)
        P*=ell
    y,z=x,P
    u0,u1,v0,v1=0,1,1,0
    count=0
    while z:
        a,rem=divmod(y,z)
        u,v=a*u1+u0,a*v1+v0
        count+=1
        if 2*n*v*v>=P:
            break
        if P%v==0:
            d=x-u*(P//v)
            if 1<d<n and n%d==0:
                return d,count,v,P
        y,z=z,rem
        u0,u1,v0,v1=u1,u,v1,v
    raise AssertionError("no verified factor in the convergents")


def decode(n,arms,records):
    scores=[[] for _ in arms]
    phases=np.exp(2j*pi*(np.arange(256)+.5)/256)
    for arm,j,z in records:
        scores[arm].append((j,z))
    residues=[]; margins=[]
    for ell,block in zip(arms,scores,strict=True):
        if not block:
            residues.append(0);margins.append(None)
            continue
        votes=np.zeros(ell,dtype=np.complex128)
        for j,z in block:
            votes[j]+=phases[z]
        strength=np.abs(np.fft.fft(votes))/len(block)
        top_two=np.partition(strength,-2)[-2:]
        margins.append(float(top_two.max()-top_two.min()))
        residues.append(int(strength.argmax()))
    d,count,v,P=recover(n,arms,residues)
    return d,count,v,P,residues,margins,list(map(len,scores))


def large():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    C=prime_after(n**3)
    b=(-C*pow(2,-1,n))%n
    k=(C+2*b)//n
    arms=[ell for ell in range(16385,32769,2) if fmpz(ell).is_prime()][:1024]
    assert len(arms)==1024
    gen=Random(12122026)
    N=524288
    s=(p-1)//2
    changed=[0,0]
    def produce():
        for _ in range(N):
            arm=gen.randrange(len(arms))
            if arm==1:
                arm=2; changed[1]+=1
            ell=arms[arm]
            j=gen.randrange(ell)
            if arm==0:
                z=256*(((q+1)*j)%ell)//ell
                changed[0]+=1
            else:
                h=(2*n*j+ell)//(2*ell)
                w=gen.randrange(s-1)-gen.randrange(s)
                z=256*((q*k*(h-w))%C)//C
            yield arm,j,z
    d,steps,v,P,magnitudes,margins,counts=decode(n,arms,produce())
    misses=[i for i,(l,r) in enumerate(zip(arms,magnitudes,strict=True)) if q%l!=r]
    assert d==q and misses==[0,1] and counts[1]==0
    return dict(n_bits=n.bit_length(),pad_bits=C.bit_length(),arms=len(arms),arm_range=[arms[0],arms[-1]],
                samples=N,corruption_probability_upper="1/512",changed_records=changed,
                smallest_nonempty_n=min(x for x in counts if x),largest_n=max(counts),
                missed_arms=[[arms[i],magnitudes[i],q%arms[i]] for i in misses],
                minimum_empirical_good_margin=round(min(m for i,m in enumerate(margins) if i not in misses),6),
                CRT_product_bits=P.bit_length(),convergents_until_verified=steps,
                successful_denominator=v,verified_proper_factor=str(d))


def baseline(p,q):
    n=p*q; C=prime_after(n**3); b=(-C*pow(2,-1,n))%n; k=(C+2*b)//n
    s=(p-1)//2
    weights=[(w,s+w if w<0 else s-1-w) for w in range(1-s,s-1)]
    N=s*(s-1); overall=Fraction(0); blind=Fraction(0); mins=[]; maxs=[]
    for ell in (7,17,31):
        all_sectors=[0]*256
        tv=[]
        for j in range(ell):
            h=(2*n*j+ell)//(2*ell)
            hist=[0]*256
            for w,weight in weights:
                z=256*((q*k*(h-w))%C)//C
                hist[z]+=weight
                all_sectors[z]+=weight
            assert sum(hist)==N
            tv.append(Fraction(sum(abs(256*c-N) for c in hist),512*N))
        overall+=sum(tv)/ell
        blind+=Fraction(sum(abs(256*c-N*ell) for c in all_sectors),512*N*ell)
        mins.append(min(tv)); maxs.append(max(tv))
    return dict(n=n,least_prime=p,cells=55,with_j=round(float(overall/3),9),
                min_conditional=round(float(min(mins)),9),max_conditional=round(float(max(maxs)),9),
                without_j=round(float(blind/3),9))


if __name__=="__main__":
    print(json.dumps(dict(large=large(),baseline=[baseline(p,q) for p,q in
        ((23,29),(101,101),(257,263),(1009,1013))]),indent=2))
