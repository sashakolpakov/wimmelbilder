"""Exact two-bit marginal for unwrapped affine grid indices on distinct semiprimes."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from random import Random
from flint import arb, fmpz, ctx
from sympy import integer_nthroot

# Fourier coefficients times 16 of ((1+cos t)/2)^2.
H = {-2:1, -1:4, 0:6, 1:4, 2:1}


def exact_cdf(n, p, a, shift, K, ell, r, precision):
    """Certified three cumulative probabilities from the actual finite sequence."""
    old = ctx.prec
    ctx.prec = precision
    try:
        alpha = arb(p).log() / arb(n).log()
        size = 1 + (K - 1 - r)//ell

        def mode(v, offset):
            phase = 2*alpha*(v*r + offset)
            if v == 0:
                return phase.cos_pi()
            step = alpha*(v*ell)
            return ((phase + (size-1)*step).cos_pi() *
                    (size*step).sin_pi() / (size*step.sin_pi()))

        first = sum(h*mode(k,0) for k,h in H.items())/16
        second = sum(h*mode(a*k,k*shift) for k,h in H.items())/16
        both = sum(c*d*mode(i+a*j,j*shift) for i,c in H.items()
                   for j,d in H.items())/256
        return [1-first-second+both,1-first,1-both]
    finally:
        ctx.prec = old


def find_native(n, ell, a, eta):
    radius = (4*eta.denominator + eta.numerator-1)//eta.numerator+2
    cap = isqrt(n)
    if radius >= cap:
        for x in range(2,cap+1):
            if n % x == 0:
                return x
        raise ValueError("Input must be a product of two distinct primes")
    for v in range(1,2*a+3):
        den = v*ell
        for k in range((den+1)//2+1):
            # Clip log-coordinate at 1/2 to retain its sqrt(n) Lipschitz bound.
            center = cap if 2*k > den else int(integer_nthroot(n**k, den)[0])
            for x in range(max(2,center-radius),min(cap,center+radius)+1):
                d = gcd(x,n)
                if 1<d<n:
                    return d
    return None


def sample(n, a, shift, K, ell, r, rand):
    assert n%2 == 1 and 0 <= r < ell <= K//2
    assert K >= (isqrt(n)+1)*n.bit_length()
    assert a == 3 or (a == 2 and shift == 0)
    q11 = 9 if a==3 else 11
    cuts = [Fraction(16+q11,64),Fraction(40,64),Fraction(64-q11,64)]
    bits = 0
    prefix = 0
    while True:
        bits += 1
        prefix = 2*prefix+rand.getrandbits(1)
        lo, hi = Fraction(prefix,2**bits), Fraction(prefix+1,2**bits)
        delta = min(max(lo-c,c-hi,0) for c in cuts)
        if delta >= Fraction(1,2**bits):
            break
    # At this first admissible prefix, delta is comparable to the realized
    # distance to the nearest cut. Its dyadic tail has a uniform geometric bound.
    factor = find_native(n,ell,a,delta/2)
    if factor is None:
        return sum(c<lo for c in cuts), False
    while True:
        precision = max(128, bits*2+n.bit_length()+abs(shift).bit_length()+K.bit_length())
        old = ctx.prec
        ctx.prec = precision
        try:
            cdf = exact_cdf(n,factor,a,shift,K,ell,r,precision)
            # Either input prime yields the same cosines at integer addresses.
            lower = arb(prefix)/fmpz(2)**bits
            upper = arb(prefix+1)/fmpz(2)**bits
            if all(x < lower or x > upper for x in cdf):
                return sum(x<lower for x in cdf), True
        finally:
            ctx.prec = old
        prefix = prefix*2**8 + rand.getrandbits(8)
        bits += 8


if __name__ == "__main__":
    rand = Random(20261212)
    for p,q in [(1009,1877),(101,149),(10007,12203)]:
        n=p*q
        K=2*(isqrt(n)+1)*n.bit_length()
        for a,s in [(3,0),(3,10**32+1),(2,0)]:
            ell,r=3,1
            labels,branches=Counter(),Counter()
            for _ in range(150):
                label,branch=sample(n,a,s,K,ell,r,rand)
                labels[label]+=1
                branches[branch]+=1
            cdf=list(map(float,exact_cdf(n,p,a,s,K,ell,r,192)))
            expected=[cdf[0],cdf[1]-cdf[0],cdf[2]-cdf[1],1-cdf[2]]
            assert min(expected)>0 and abs(sum(expected)-1)<1e-12
            print(n,a,s,'fast',branches[False],'factored',branches[True],
                  'counts',[labels[i] for i in range(4)],
                  'true',[round(x,7) for x in expected])
