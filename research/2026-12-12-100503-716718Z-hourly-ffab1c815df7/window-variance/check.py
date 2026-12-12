import json
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def check(words):
    n = prod(words)
    L = (2*n-1).bit_length()
    primes = sorted(set(words))
    e, rho, blocks = [], [], []
    for p in primes:
        j = p.bit_length()-1
        width = 2**(j*j//L)
        pi = F(width, 2**j)
        blocks.append((j, (p-2**j)//width))
        u = 2-F(1,p)
        local = (p-2)*(1-F(1,p))**2/(p-2+u**L)
        e.append(local)
        rho.append(1-(1-local)*(1-pi))
    failure = 1-prod(1-x for x in e)
    mass = mean = second = F(0)
    for pattern in product((False,True), repeat=len(primes)):
        prob = prod(v if h else 1-v for h,v in zip(pattern,rho))
        estimate = 1-prod(1-x/r for h,x,r in zip(pattern,e,rho) if h)
        assert 0 <= estimate <= 1
        mass += prob
        mean += prob*estimate
        second += prob*estimate**2
    assert mass == 1 and mean == failure
    variance = second-mean**2
    conditional_bound = sum(x*x/r for x,r in zip(e,rho))
    assert variance <= conditional_bound
    relvar = variance/(failure*failure)
    assert relvar**4 <= 2**(12+L)
    same = sum(a == b for a,b in combinations(blocks,2))
    return dict(n=n, length=L, patterns=2**len(primes), shared_block_pairs=same,
                relative_variance=float(relvar), exact_unbiased=True)


fixtures = [(3,), (3,3,5), (3,5,7,11), (101,103), (17,17,1009),
            (1009,1013), (1009,1013,1019)]
print(json.dumps([check(f) for f in fixtures], indent=2))
