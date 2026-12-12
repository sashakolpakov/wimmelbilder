"""Exact singleton weights, centered ticket means, and first-band prime lists."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
import json

from check import atan_bounds, factors, mu_sieve, phi_ratio


def marked_calibration(h, A, mu, pi_lo, pi_hi):
    M = 2 ** (64 * A).bit_length() - 1
    period = 2 * h
    odd_rad = 1
    for prime in factors(h):
        if prime % 2:
            odd_rad *= prime
    residue_samples = {
        d: [((d*k)**2) % h if k % 2 else -1 for k in range(1, period + 1)]
        for d in range(h)
    }
    support = {}
    for d, samples in residue_samples.items():
        counts = Counter(samples)
        support[d] = [counts[i] for i in range(h)]
    euler = Fraction(1)
    for prime in factors(period):
        euler /= 1 - Fraction(1, prime**2)
    coeff = [Fraction(0)] * h
    for g in range(1, odd_rad + 1):
        if odd_rad % g == 0:
            for r in range(h):
                coeff[r] += Fraction(mu[g]*support[g % h][r], g*g*period)
    coeff = [6*A*euler*c for c in coeff]
    physical = [Fraction(0)] * h
    for a in range(1, A+1, 2):
        physical[(a*a) % h] += phi_ratio(a)
    scale = 1 << 80
    lower = [0] * h
    used = 0
    for d in range(1, M+1, 2):
        if not mu[d]:
            continue
        used += 1
        residues = residue_samples[d % h]
        coordinates = support[d % h]
        assert coordinates == support[gcd(d, odd_rad) % h]
        turns, tail = divmod(A//d, period)
        end_counts = Counter(residues[:tail])
        for r, count in enumerate(coordinates):
            difference = period*d*(count*turns + end_counts[r]) - A*count
            assert abs(difference) <= 4*h*period*d
            lower[r] += (scale*mu[d]*difference) // (period*d*d)
    max_error = Fraction(0)
    for r, c in enumerate(coeff):
        main_lo, main_hi = sorted((c / pi_hi**2, c / pi_lo**2))
        lo = main_lo + Fraction(lower[r], scale)
        hi = main_hi + Fraction(lower[r]+used, scale)
        error = max(abs(lo-physical[r]),abs(hi-physical[r]))
        assert error <= Fraction(A, 2*M)
        max_error = max(max_error, error)
    return {'modulus':h, 'A':A, 'M':M, 'residues':h,
            'max_abs_error_bound':float(max_error), 'tail_budget':A/(2*M)}


def first_band(N, h):
    primes = factors(N)
    p = min(primes)
    Y = 2 ** ((p-1).bit_length()-1)
    cap = min(2*Y, isqrt(N))
    model = [Fraction(0)] * h
    baseline = [Fraction(0)] * h
    for x in range(Y+1, cap+1):
        if x % 2 == 0:
            continue
        weight = Fraction(1)
        for ell, exponent in factors(x).items():
            if ell not in primes:
                weight *= 0 if exponent%2 else Fraction(ell-1, ell)
        model[x % h] += weight
        a = isqrt(x)
        if a*a == x:
            baseline[x % h] += phi_ratio(a)
    counts = Counter(q % h for q in primes if Y < q <= cap)
    assert all(model[r]-baseline[r] == counts[r] for r in range(h))
    return {'N':N,'Y':Y,'end':cap,'modulus':h,'native_counts':dict(sorted(counts.items()))}


if __name__ == "__main__":
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    pi_lo,pi_hi = 16*a-4*d, 16*b-4*c
    mu = mu_sieve(2**(64*257).bit_length()-1)
    fixtures = [marked_calibration(h,A,mu,pi_lo,pi_hi) for h in (6,8,15) for A in (1,17,257)]
    bands = [first_band(n,h) for n in (25,625,655,3127) for h in (6,8,15)]
    print(json.dumps({'calibration':fixtures,'first_bands':bands},indent=2,sort_keys=True))
