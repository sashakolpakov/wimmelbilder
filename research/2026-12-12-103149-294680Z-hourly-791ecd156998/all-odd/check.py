"""Finite checks and an exact product-noise sampler using a local Legendre tag."""
from collections import Counter
from fractions import Fraction
import json
from math import gcd, prod
from random import SystemRandom


def powers(value):
    p = 3
    while p*p <= value:
        if value % p == 0:
            power = 1
            while value % p == 0:
                value //= p
                power *= p
            yield p,power
        p += 2
    if value > 1:
        yield value,value


def conditional_coset(n, x, a, b, tag):
    """Return the least representative and step using only the sampled gcd."""
    if n <= 1 or n%2 == 0 or gcd(tag,n) != 1:
        raise ValueError("n must be odd and greater than one, and tag must be a unit")
    g = gcd(x,n)
    value, modulus = 0,1
    for p, power in powers(g):
        local = a if pow(tag,(p-1)//2,p)==1 else b
        value += modulus * ((local-value) * pow(modulus,-1,power) % power)
        modulus *= power
    assert modulus==g
    return value, modulus


def sample(n,a,b,tag,rng=None):
    rng = SystemRandom() if rng is None else rng
    x = rng.randrange(n)
    offset,step = conditional_coset(n,x,a,b,tag)
    return x, offset+step*rng.randrange(n//step)


def check(n, pp):
    tag = next(t for t in range(2,n) if gcd(t,n)==1)
    mean = Fraction(sum(gcd(x,n) for x in range(n)),n)
    assert mean == prod(1+e*(1-Fraction(1,p)) for p,e in pp)
    counts = dict(n=n,tag=tag,mean_gcd=str(mean),conditional_histograms=0,
                  direct_pairs=0,interval_comparisons=0)
    for a,b in ((0,1),(2,5),(7,7),(3,9)):
        c = next(i for i in range(n) if all((i-(a if pow(tag,(p-1)//2,p)==1 else b))%(p**e)==0
                                             for p,e in pp))
        total = Counter()
        for x in range(n):
            values=Counter((c+x*y)%n for y in range(n))
            start, step=conditional_coset(n,x,a,b,tag)
            assert values=={i:step for i in range(start,n,step)}
            total.update(values)
            counts['conditional_histograms']+=1
            counts['direct_pairs']+=n
        prefix=[0]
        for z in range(n):
            prefix.append(prefix[-1]+total[z])
        for lo in range(n+1):
            for hi in range(lo,n+1):
                error=abs(prefix[hi]-prefix[lo]-(hi-lo)*n)
                assert error<=n*mean
                counts['interval_comparisons']+=1
    return counts


if __name__=='__main__':
    fixtures=[(9,[(3,2)]),(25,[(5,2)]),(27,[(3,3)]),(45,[(3,2),(5,1)]),
              (63,[(3,2),(7,1)]),(105,[(3,1),(5,1),(7,1)])]
    print(json.dumps([check(n,pp) for n,pp in fixtures],sort_keys=True,indent=2))
