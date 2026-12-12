"""Sample a cyclic Fejer displacement using public n and kernel order L."""
from fractions import Fraction
from math import lcm
from flint import arb, ctx


def exact_envelope(n, length):
    """Return shell intervals, pointwise ceilings and their exact integer quotas."""
    assert n >= 3 and n % 2 == 1 and 1 <= length <= n
    cells = [(0, 0, Fraction(length))]
    lower = 1
    while lower <= n//2:
        upper = min(2*lower-1, n//2)
        bound = min(Fraction(length), Fraction(n*n, 4*length*lower*lower))
        cells.extend([(lower, upper, bound), (n-upper, n-lower, bound)])
        lower *= 2
    den = lcm(*(b.denominator for lo, hi, b in cells))
    weights = [int(den*b)*(hi-lo+1) for lo, hi, b in cells]
    assert sum(weights) <= 8*n*den
    return cells, weights, den


def kernel(n, length, t):
    """Unnormalized Fejer value, to current Arb precision."""
    if t % n == 0:
        return arb(length)
    if length == 1:
        return arb(1)
    if length*t % n == 0:
        return arb(0)
    a = (arb(length*t % n)/n).sin_pi()
    b = (arb(t % n)/n).sin_pi()
    return (a/b)**2 / length


def accept(n, length, t, bound, rng):
    if t == 0 or length == 1:
        return True
    if (length*t) % n == 0:
        return False
    ticket = 0
    bits = 0
    while True:
        ticket = (ticket << 24) + rng.getrandbits(24)
        bits += 24
        with ctx.workprec(bits + 5*n.bit_length() + 40):
            prob = kernel(n, length, t) * bound.denominator / bound.numerator
            lo = arb(ticket) / (1 << bits)
            hi = arb(ticket+1) / (1 << bits)
            if hi < prob:
                return True
            if lo > prob:
                return False


def draw(n, length, envelope, rng):
    cells, weights, _ = envelope
    attempt = 0
    while True:
        attempt += 1
        u = rng.randrange(sum(weights))
        for (lo, hi, bound), w in zip(cells, weights):
            if u < w:
                break
            u -= w
        t = rng.randrange(lo, hi+1)
        if accept(n, length, t, bound, rng):
            return t, attempt
