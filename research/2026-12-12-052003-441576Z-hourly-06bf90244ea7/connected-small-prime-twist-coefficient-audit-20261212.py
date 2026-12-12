"""Exact arithmetic checks of the two-branch small-helper construction."""
from functools import cache
from math import gcd
from sympy import divisors, factorint, isprime, legendre_symbol, primerange


def dyadic(x, bad):
    if not x % 2:
        return 0
    if bad in (1, 5):
        return 1 if x % 4 == 1 else -1
    return 1 if x % 8 in (1, 7) else -1


def check(p, q, cap, previous=None):
    N = p*q
    bad = {1: 1, 3: 7, 5: 5, 7: 7}[N % 8]
    r = 5 if bad == 1 else 1
    W = 6*N*(previous or 1)

    @cache
    def chi(x):
        return int(legendre_symbol(x, p))*int(legendre_symbol(x, q))

    @cache
    def eta(x):
        return dyadic(x, bad)

    positives = negatives = direct = lower = 0
    for n in range(1, cap+1):
        if gcd(n, W) != 1:
            continue
        coeff = 1
        for l, e in factorint(n).items():
            typ = chi(l)*eta(l)
            assert typ in [-1,1]
            coeff *= (e+1 if typ==1 else int(e%2==0))
        convolution = sum(chi(d)*eta(n//d) for d in divisors(n))
        assert coeff*chi(n) == convolution
        if chi(n)<0:
            negatives += coeff
            if coeff:
                assert any(chi(l)==-1 and eta(l)==-1 and l%8!=bad and e%2 for l,e in factorint(n).items())
        else:
            positives += coeff
        if isprime(n) and n%8==r:
            if chi(n)<0:
                assert n%8!=bad
                direct+=1
            else:
                assert coeff == 2
                lower+=2
    assert positives>=lower
    return positives+negatives, negatives, direct, lower


if __name__=='__main__':
    total=0
    for p,q in [(5,13),(7,13),(5,17),(5,19),(19,37),(17,43),(23,43),(17,47)]:
        # Exercise each dyadic bad cell and the second, adaptively excluded prime.
        bad={1:1,3:7,5:5,7:7}[p*q %8]
        ell=next(l for l in primerange(5,300) if l not in (p,q) and l%8!=bad and legendre_symbol(l,p)*legendre_symbol(l,q)==-1)
        for t in [64,257,1024]:
            for prior in [None, int(ell)]:
                total+=1
                check(p,q,t,prior)
    print(total,'exact packets checked')
