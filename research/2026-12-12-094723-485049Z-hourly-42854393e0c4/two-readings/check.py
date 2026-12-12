"""Decode prime count and sum from two half-integer roundings."""
import json
from decimal import Decimal, getcontext
from itertools import product
from math import prod

getcontext().prec = 120
getcontext().Emin = -9999999
D = Decimal


def check_base(k):
    # Lucas-Lehmer certificate for the three named prime exponents.
    p = 2**k - 1
    s = 4
    for _ in range(k - 2):
        s = (s*s - 2) % p
    assert s == 0
    return p


def scaled_failure(primes, h):
    scaled = D(0)
    two_h_inv = D(2) ** -h
    for p0 in primes:
        p = D(p0)
        a = (p - 2) * (1 - 1/p)**2
        beta_h = (1 + 1/(2*p-1))**h
        next_term = a * beta_h / (1 + (p - 2) * beta_h * two_h_inv)
        scaled += next_term * (1 - scaled * two_h_inv)
    return scaled


def decode(values, h):
    twice_lo, twice_hi = (round(2*v) for v in values)
    count = twice_hi - twice_lo
    twice_sum = twice_lo - (h-8)*count
    assert twice_sum % 2 == 0
    return count, twice_sum // 2


def test(exponents):
    words = [check_base(e) for e in exponents]
    primes = sorted(set(words))
    n = prod(words)
    L = (2*n - 1).bit_length()
    h = 512*L
    means = [scaled_failure(primes, j) for j in (h, h+1)]
    residuals = [abs(means[i] - sum(primes) - (D(h+i)/2 - 4)*len(primes))
                 for i in range(2)]
    assert max(residuals) < D(1)/32
    for signs in product((-1, 1), repeat=2):
        shifted = [v + D(s)/16 for v, s in zip(means, signs)]
        assert decode(shifted, h) == (len(primes), sum(primes))
    return dict(base_exponents=exponents, L=L, h=h, recovered_count=len(primes),
                recovered_sum=sum(primes), max_rounding_residual=str(max(residuals)),
                offset_pairs_passed=4)


print(json.dumps([test(e) for e in [(61, 89), (61, 61, 107), (61, 89, 107)]],
                 indent=2))
