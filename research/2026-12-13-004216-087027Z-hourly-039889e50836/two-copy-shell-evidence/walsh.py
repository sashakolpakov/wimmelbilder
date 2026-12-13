from fractions import Fraction
from functools import cache
from math import gcd
import json


def decode(n, reading):
    bitlen = (n-1).bit_length()
    def mixed_sum(mask):
        roots_total = round(4*reading(mask))
        anchors = 1 + (-1)**((1 & mask).bit_count() % 2)
        return roots_total-anchors
    singles = [mixed_sum(1<<j) for j in range(bitlen)]
    i = singles.index(0)
    value = 0
    for j, m in enumerate(singles):
        paired = 2 if j == i else mixed_sum((1<<i)|(1<<j))
        assert m+paired in (-2,2)
        if m+paired == -2:
            value |= 1<<j
    assert value not in (0,1) and value*(value-1)%n==0
    return value


def run(p, q):
    n = p*q
    col = [(p*(x%p==0)-1)*(q*(x%q==0)-1) for x in range(n)]
    weight = [(a*col[x-1])**2 for x,a in enumerate(col)]
    total = sum(weight)
    @cache
    def exact(mask):
        numerator = sum(w if (mask&x).bit_count()%2 == 0 else -w for x,w in enumerate(weight))
        return Fraction(numerator,total)
    out = []
    for noise in ('none','plus','minus','alternating'):
        queries = []
        def read(mask):
            queries.append(mask)
            err = {'none':0,'plus':1,'minus':-1,'alternating':(-1)**len(queries)}[noise]
            return exact(mask)+Fraction(err,16)
        u = decode(n,read)
        assert 1<gcd(u,n)<n
        out.append({'noise':noise,'queries':len(queries),'mixed':u})
    return {'n':n,'controls':out}

print(json.dumps([run(p,q) for p,q in [(67,71),(73,79),(131,137)]],indent=2,sort_keys=True))
