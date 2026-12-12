"""Exact conditioned rounded angular CDF on a prime pad, using only integer arithmetic."""
from bisect import bisect_right
from fractions import Fraction
from math import gcd, isqrt


def floor_sum(length, modulus, slope, intercept):
    """Sum floor((slope*j+intercept)/modulus), 0 <= j < length."""
    total = 0
    while True:
        whole, slope = divmod(slope, modulus)
        total += whole * (length - 1) * length // 2
        whole, intercept = divmod(intercept, modulus)
        total += whole * length
        top = slope * length + intercept
        if top < modulus:
            return total
        length, intercept = divmod(top, modulus)
        slope, modulus = modulus, slope


def count_below(lo, hi, m, slope, offset, cut):
    """Number of integers t in [lo,hi) with (slope*t+offset) % m < cut."""
    length = hi - lo
    start = slope * lo + offset
    return length + floor_sum(length, m, slope, start) - floor_sum(length, m, slope, start + m - cut)


def weights(p):
    s = (p - 1) // 2
    for w in range(1 - s, s - 1):
        multiplicity = min(s - 1, s - 2 - w) - max(0, -w) + 1
        yield w, multiplicity


def cdf(p, m, a, b, lo, hi, cuts):
    s = (p - 1) // 2
    inv = pow(p, -1, m)
    slope = ((a + b) * s - b) * inv % m
    unit = (a + 3*b) * inv % m
    totals = [0] * len(cuts)
    for w, mult in weights(p):
        for j, cut in enumerate(cuts):
            totals[j] += mult * count_below(lo, hi, m, slope, w * unit, cut)
    size = s * (s - 1) * (hi - lo)
    return [Fraction(x, size) for x in totals]


def sample(n, m, a, b, lo, hi, cuts, rng):
    """Native n must be composite, coprime to 6, and m a supplied prime > sqrt(n)."""
    if n < 25 or gcd(n, 6) != 1 or m <= isqrt(n) or not 0 <= lo < hi <= m:
        raise ValueError("invalid input")
    if gcd(a + 3*b, n) != 1:
        raise ValueError("the effective coefficient must be coprime to n")
    cuts = tuple(cuts)
    if any(not 0 < c < m for c in cuts) or tuple(sorted(set(cuts))) != cuts:
        raise ValueError("cuts must be increasing internal integers")
    beta = Fraction(4*(abs(a)+abs(b)), m) + Fraction(24, hi-lo)
    bits = n.bit_length() + (len(cuts)+1).bit_length() + 8
    prefix = rng.getrandbits(bits)
    public = [Fraction(c,m) for c in cuts]
    previous, height = 4, 4
    tests = 0

    def finish(label, repair):
        return label, dict(bits=bits, prefix=prefix, repair=repair, tests=tests)

    if not cuts:
        return finish(0, False)
    while True:
        limit = min(height, isqrt(n))
        for d in range(previous+1, limit+1):
            tests += 1
            if n % d == 0:
                actual = cdf(d,m,a,b,lo,hi,cuts)
                while True:
                    left = Fraction(prefix, 1 << bits)
                    right = Fraction(prefix+1, 1 << bits)
                    index = bisect_right(actual,left)
                    if index == bisect_right(actual,right):
                        return finish(index,True)
                    prefix = 2*prefix+rng.getrandbits(1)
                    bits += 1
        if limit == isqrt(n):
            raise ValueError("expected a composite native modulus")
        left = Fraction(prefix, 1 << bits)
        right = Fraction(prefix+1, 1 << bits)
        index = bisect_right(public,left)
        clearance = min(max(left-c,c-right,Fraction(0)) for c in public)
        if clearance > Fraction(5,height)+beta:
            return finish(index,False)
        previous, height = limit, 2*height
