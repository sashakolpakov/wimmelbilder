"""Exact common-rank sampling on a composite n coprime to six and prime-preserving pads."""
from bisect import bisect_right
from fractions import Fraction as F
from math import gcd, isqrt, lcm


def first_fiber(pads, residues):
    if len(pads) != len(residues):
        raise ValueError("one residue is required per pad")
    left, right = F(0), F(1)
    for m, r in zip(pads, residues):
        if m < 1 or not 0 <= r < m:
            raise ValueError("invalid first residue")
        left = max(left, F(r, m))
        right = min(right, F(r + 1, m))
    if left >= right:
        raise ValueError("empty first fiber")
    return left, right


def primitive(z, cut):
    integer = z.numerator // z.denominator
    return integer * cut + min(z - integer, cut)


def known_cdf(s, interval, cut):
    left, right = interval
    scaled = s * cut
    integer = scaled.numerator // scaled.denominator
    frac = scaled - integer
    total = primitive((s - 1) * right, frac) - primitive((s - 1) * left, frac)
    return (integer + total / ((s - 1) * (right - left))) / s


def sample(n, pads, cut_rule, rng, *, first=None):
    """Return (first vector, common second cut-bin, audit). cut_rule sees the first vector.

    The caller supplies a composite n >= 25 coprime to six. The least prime of
    every pad must be at least the least prime of n, with the unit pad allowed.
    """
    if n < 25 or gcd(n, 6) != 1 or any(m < 1 for m in pads):
        raise ValueError("invalid native modulus or pad")
    if first is None:
        denominator = lcm(*pads)
        index = rng.randrange(denominator)
        first = tuple(m * index // denominator for m in pads)
    else:
        first = tuple(first)
    interval = first_fiber(pads, first)
    raw = [F(c) for c in cut_rule(first)]
    if any(c < 0 or c > 1 for c in raw):
        raise ValueError("cuts must lie in [0,1]")
    cuts = sorted(set(raw) - {F(0), F(1)})
    bits = n.bit_length() + (len(cuts) + 1).bit_length() + 8
    prefix = rng.getrandbits(bits)
    trials = 0

    def report(label, repaired):
        return first, label, dict(bits=bits, prefix=prefix, divisions=trials, repaired=repaired)

    if not cuts:
        return report(0, False)
    limit = isqrt(n)
    previous = 4
    height = 4
    while True:
        bound = min(height, limit)
        for d in range(previous + 1, bound + 1):
            trials += 1
            if n % d == 0:
                exact = [known_cdf((d - 1) // 2, interval, c) for c in cuts]
                while True:
                    lo, hi = F(prefix, 1 << bits), F(prefix + 1, 1 << bits)
                    left_label = bisect_right(exact, lo)
                    if left_label == bisect_right(exact, hi):
                        return report(left_label, True)
                    prefix = 2 * prefix + rng.getrandbits(1)
                    bits += 1
        if bound == limit:
            raise ValueError("the input must be composite")
        lo, hi = F(prefix, 1 << bits), F(prefix + 1, 1 << bits)
        index = bisect_right(cuts, lo)
        # The adjacent boundaries suffice, since the cuts are sorted.
        clearance = F(1)
        if index:
            clearance = min(clearance, lo - cuts[index - 1])
        if index < len(cuts):
            clearance = min(clearance, cuts[index] - hi)
        if clearance > F(2, height - 1):
            return report(index, False)
        previous = bound
        height *= 2


def small_prime_sites(n, pads, rng, *, first=None):
    """Return both full residue vectors when the known native least prime is 2 or 3."""
    if n < 4 or gcd(n, 6) == 1 or any(m < 1 for m in pads):
        raise ValueError("expected an input with known least prime 2 or 3")
    p = 2 if n % 2 == 0 else 3
    if any(p == 3 and m % 2 == 0 for m in pads):
        raise ValueError("pad changes the least prime")
    if first is None:
        grid = lcm(*pads)
        k = rng.randrange(grid)
        first = tuple(m * k // grid for m in pads)
    else:
        first = tuple(first)
    a, b = first_fiber(pads, first)
    rates = []
    for m in pads:
        native = n * m
        divisor = next(d for d in range(4, 10) if 3 * native % d == 0)
        lower = 3 * native // divisor
        rates.append((native - lower, lower))
    grid = lcm(a.denominator, b.denominator, *(rate for rate, lower in rates))
    x = F(rng.randrange(int(a * grid), int(b * grid)), grid)
    turns = n - n // p
    rank = (rng.randrange(turns) + x) / turns
    second = tuple((lower + int(rate * rank)) % m for m, (rate, lower) in zip(pads, rates))
    return first, second
