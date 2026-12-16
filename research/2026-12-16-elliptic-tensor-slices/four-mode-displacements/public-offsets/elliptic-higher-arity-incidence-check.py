"""Verify the two-coordinate fiber bounds and sample genuine native binary products."""
from collections import Counter
from itertools import product
import json
from pathlib import Path
from random import Random

from flint import fmpz

here=Path(__file__).resolve().parent
fiber, sample = [], []
for r in range(5,133):
    if not fmpz(r).is_prime():
        continue
    pairs=Counter()
    vals=range(1,r)
    def move(z):
        return (6912-z)**3 * pow(27*z*z,-1,r) % r
    points=[(x,move(x)) for x in vals if x!=1728%r and move(x)]
    for (x,hx),(y,hy) in product(points,repeat=2):
        pairs[x*y%r,hx*hy%r]+=1
    ratio=Counter(v*pow(x,-1,r)%r for x,v in points)
    assert max(pairs.values())<=6 and max(ratio.values())<=3
    fiber.append([r,max(pairs.values()),max(ratio.values())])
for candidate in (2**24,2**25):
    r=candidate+1
    while not fmpz(r).is_prime():
        r+=2
    rng=Random(836269+r)
    def side():
        active=[1]
        for _ in range(10):
            z=rng.randrange(1,r)
            while z==1728:
                z=rng.randrange(1,r)
            h=(6912-z)**3*pow(27*z*z,-1,r)%r
            active=[y*v%r for y in active for v in (z,h) if v]
        return set(active)
    n=2048
    hits=sum(not side().isdisjoint(side()) for _ in range(n))
    m=20; count=2**m; h=r-2
    lower=(count-m-1)*(r-3)/h**2*(1-m/h)-9*count*(count-1)/(2*h**2)
    upper=(count+2)/h
    sample.append(dict(prime=r,draws=n,hits=hits,frequency=hits/n,
                       analytical_lower=lower,analytical_upper=upper))
out=dict(pair_fibers=fiber,native_samples=sample)
(here/'elliptic-higher-arity-incidence-check.json').write_text(json.dumps(out,indent=1)+'\n')
print(sample)
