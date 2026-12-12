from fractions import Fraction
from math import atan2, cos, pi, sin
from random import Random
from hashlib import sha256
import json
from flint import fmpz

ANGLES=[2*pi*(i+0.5)/256 for i in range(256)]
COS=[cos(x) for x in ANGLES]
SIN=[sin(x) for x in ANGLES]

def decode(n, bins):
    # All float operations refer to a single bounded circular phase.
    previous=Fraction(0)
    for j,row in enumerate(bins):
        x=sum(count*z for count,z in zip(row,COS))
        y=sum(count*z for count,z in zip(row,SIN))
        if not (x or y):
            raise ValueError("empty angular estimate")
        angle=Fraction(round(4096*atan2(y,x)/(2*pi)),4096)
        current=angle if not j else (angle+round((1<<j)*previous-angle))/(1<<j)
        previous=current
    return round(1/previous) if previous else 0

def run(p, q, exponents, seed):
    n=p*q
    pads=[(1<<e)-1 for e in exponents]
    assert all(c>=n**3 and fmpz(c).is_prime() for c in pads)
    params=[]
    for c in pads:
        b=(-c*pow(2,-1,n))%n
        params.append((c,b,pow(p,-1,c),p*c,c+2*b))
    L=(n-1).bit_length()
    bins=[[0]*256 for _ in range(L+1)]
    rng=Random(seed)
    s=(p-1)//2
    for i in range(2048*(L+1)):
        j=rng.randrange(L+1)
        c,b,inv,period,scale=params[rng.getrandbits(1)]
        w=rng.randrange(s-1)-rng.randrange(s)
        num=scale*((1<<j)-w)%period
        idx=num*256//period
        if i<256:
            v=inv*((2<<j)-2*w)%c
            assert idx==((b*v)%c)*256//c
        bins[j][idx]+=1
    found=decode(n,bins)
    assert found==p and n%found==0
    return dict(bits=n.bit_length(),records=2048*(L+1),arms=L+1,min_per_arm=min(map(sum,bins)),
                recovered=str(found),histogram=sha256(json.dumps(bins,separators=(',',':')).encode()).hexdigest())

if __name__=="__main__":
    tests=[(23,29,[61,89],12367),(29,29*31,[61,89],7821),
           (664613997892457936451903530140184963,996920996838686904677855295210326351,[1279,2203],92130)]
    print(json.dumps([run(*test) for test in tests],indent=2))
