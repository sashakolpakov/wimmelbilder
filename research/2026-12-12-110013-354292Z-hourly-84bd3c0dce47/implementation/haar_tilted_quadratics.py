"""Exact first-harmonic tilts on any odd modulus. Requires only the sibling Fejer module."""
import argparse
from fractions import Fraction
import json
from math import gcd, prod
import random

from fejer_aligned_sampler import _sin_pi_bounds, coin, unit


def first_value(n, rng):
    """Zero tickets discover only native primes on this particular row."""
    ticket = rng.randrange(n)
    unseen = gcd(ticket, n)
    residual = n
    values = []
    p = 3
    while unseen > 1:
        if p*p > unseen:
            p = unseen
        if unseen % p:
            p += 2
            continue
        while unseen % p == 0:
            unseen //= p
        power = 1
        while residual % p == 0:
            residual //= p
            power *= p
        values.append((power, p*rng.randrange(power//p)))
        p += 2
    result = ticket*ticket % residual
    modulus = residual
    for power, value in values:
        correction = (value-result)*pow(modulus, -1, power) % power
        result += modulus*correction
        modulus *= power
    return result


def score_coin(n, angle, kappa, rng):
    """Accept with (1+kappa*cos(2*pi*angle/n))/2 using certified enclosures."""
    if kappa == 0:
        return bool(rng.getrandbits(1))
    angle %= n
    if angle == 0:
        return coin((1+kappa)/2, rng)
    prefix = bits = 0
    while True:
        prefix = (prefix << 12) + rng.getrandbits(12)
        bits += 12
        lo, hi = _sin_pi_bounds(min(angle, n-angle), n, bits+6)
        # cos(2t) = 1 - 2 sin(t)^2. No division by a small sine is needed.
        ends = [(1 + kappa*(1-2*t*t))/2 for t in (lo, hi)]
        if Fraction(prefix+1, 1 << bits) <= min(ends):
            return True
        if Fraction(prefix, 1 << bits) >= max(ends):
            return False


def bandwidth_two_noise(n, rng):
    while True:
        error = rng.randrange(n)
        if score_coin(n, error, Fraction(1), rng):
            return error


def _profile(n, kappas):
    if not isinstance(n, int) or n < 3 or n % 2 == 0:
        raise ValueError("n must be an odd integer at least 3")
    profile = tuple(Fraction(k) for k in kappas)
    if any(abs(k) > 1 for k in profile):
        raise ValueError("each rational score coefficient must lie in [-1,1]")
    return profile, prod((1+k/2 for k in profile), start=Fraction(1))


def masked_second(n, value, rng):
    native = gcd(n, pow(value, n.bit_length()+1, n))
    other = n//native
    fresh = unit(native, rng)
    if other == 1:
        return fresh
    residue = value*pow(unit(other, rng), 2, other) % other
    return fresh + native*((residue-fresh)*pow(native, -1, other) % other)


def sample(n, kappas, *, tilted=True, include_target=False, rng=None):
    """Return the parent and each numerical row in its original or tilted joint law."""
    profile, W = _profile(n, kappas)
    rng = random.SystemRandom() if rng is None else rng
    if tilted:
        while True:
            if coin(W/(n-1+W), rng):
                parent = 1
            else:
                index = rng.randrange(n-1)
                parent = index if index == 0 else index+1
            if gcd(parent,n)==1:
                break
    else:
        parent = unit(n, rng)
    rows = []
    for kappa in profile:
        while True:
            s = first_value(n, rng)
            a = rng.randrange(n)
            b = (s-parent*parent-a*parent) % n
            error = bandwidth_two_noise(n, rng)
            report = (1+a+b+error) % n
            if not tilted or score_coin(n, report-s, kappa, rng):
                break
        row = dict(A=a, B=b, S=s, E=error, Z=report)
        if include_target:
            site = pow(parent, 2, n)
            row['second_target'] = masked_second(n, (site*site+a*site+b) % n, rng)
        rows.append(row)
    return dict(U=parent, rows=rows)


def estimate_normalizer(n, kappas, *, rng=None):
    """Exact rational unbiased estimate of the ordinary (unnormalized) mean."""
    _, W = _profile(n,kappas)
    rng = random.SystemRandom() if rng is None else rng
    count = 1
    while gcd(rng.randrange(n),n)!=1:
        count += 1
    return 1+(W-1)*count/n


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int)
    parser.add_argument('kappa', nargs='+', help='rational score coefficients, e.g. 1/2')
    parser.add_argument('--untilted', action='store_true')
    parser.add_argument('--second-target', action='store_true')
    parser.add_argument('--estimate', action='store_true')
    parser.add_argument('--seed', type=int, help='deterministic finite replay only')
    args = parser.parse_args()
    rng = random.Random(args.seed) if args.seed is not None else random.SystemRandom()
    if args.estimate:
        print(estimate_normalizer(args.n, args.kappa, rng=rng))
    else:
        print(json.dumps(sample(args.n,args.kappa,tilted=not args.untilted,
                                include_target=args.second_target,rng=rng),sort_keys=True))
