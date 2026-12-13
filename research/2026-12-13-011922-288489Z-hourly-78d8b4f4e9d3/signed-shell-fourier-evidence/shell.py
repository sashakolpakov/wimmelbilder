"""Public labels, window certificates, and small exact-argument Fourier computations."""
from collections import Counter
from itertools import combinations,product
from math import gcd
from small_roots import cert_tile


def formal():
    # Store twice the intercept and slope, followed by the integral signed mark.
    return [(a+b,s*(b-a),(-1)**(a+b)) for a,b,s in product((0,1),(2,3),(-1,1))]


def public_alias_pairs(n,stride,shift=0):
    """Monic quadratics whose non-global roots give verified divisors."""
    pairs=set()
    inv2=pow(2,-1,n)
    for (a,b,_),(c,d,_) in combinations(formal(),2):
        B=b-d
        if not B:continue
        g=gcd(B,n)
        if g!=1:return {},g
        for sign in (-1,1):
            x=(sign*stride*(a-c)*inv2+shift)%n
            y=sign*stride*B*inv2%n
            pairs.add(tuple(sorted(((x+y)%n,(x-y)%n))))
    return pairs,1


def search(n,stride,shift,radius,counters,direct=False):
    pairs,g=public_alias_pairs(n,stride,shift)
    if g!=1:
        assert g<n
        return [g]
    factors=set()
    for left,right in sorted(pairs):
        if direct:
            candidates=(z for z in range(-radius,radius+1) if (z-left)*(z-right)%n==0)
            counters['direct_candidates']+=2*radius+1
        else:
            candidates=cert_tile(n,(left,right),0,radius,counters)
        for z in candidates:
            if z%n in (left,right):continue
            g=gcd(z-left,n)
            assert 1<g<n and n%g==0
            factors.add(g)
        counters['quadratic_tests']+=1
    return sorted(factors)


def mixed(p,q):
    return (1+p*((-2)*pow(p,-1,q)%q))%(p*q)


def true_sites(n,v):
    inv2=pow(2,-1,n)
    return sorted([((a+b*v)*inv2%n,s) for a,b,s in formal()])


def eigenspectrum(n,v):
    return [((x-y)%n,s*t) for (x,s),(y,t) in combinations(true_sites(n,v),2)]


def public_spectrum(n):
    inv2=pow(2,-1,n)
    return [((a-c)*inv2%n,s*t) for (a,b,s),(c,d,t) in combinations(formal(),2) if b==d]
