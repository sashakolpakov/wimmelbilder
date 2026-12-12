"""Certify absence of a nonzero universal difference, or produce a proper factor.

The caller supplies an odd composite n with at least two distinct prime divisors
and a quadratic radicand coprime to n. Perfect powers have an integer-root exit.
For Las Vegas runs pass an independent random generator. A seeded one is used in tests.
"""
from collections import defaultdict
from dataclasses import dataclass
from math import gcd

from product import ONE, QuadraticPolynomials, Work, mul, power


@dataclass(frozen=True)
class Clearance:
    scalar: int
    torus: tuple


def groups(vectors):
    result = defaultdict(set)
    for s, t in vectors:
        result[s + t].add(s)
    return result


def unequal_rectangles(left, right):
    left, right = set(left), set(right)
    if not left or not right:
        return
    values = sorted(left | right)
    if len(values) < 2:
        return
    pivot = values[len(values) // 2]
    la, lb = {x for x in left if x < pivot}, {x for x in left if x >= pivot}
    ra, rb = {x for x in right if x < pivot}, {x for x in right if x >= pivot}
    if la and rb:
        yield sorted(la), sorted(rb)
    if lb and ra:
        yield sorted(lb), sorted(ra)
    yield from unequal_rectangles(la, ra)
    yield from unequal_rectangles(lb, rb)


def norm(x, n, a):
    return (x[0] * x[0] - a * x[1] * x[1]) % n


def draw_base(n, a, torus, rng):
    while True:
        if not torus:
            x = rng.randrange(n)
            if gcd(x, n) == 1:
                return (x, 0)
            continue
        x, y = rng.randrange(n), rng.randrange(n)
        d = norm((x, y), n, a)
        if gcd(d, n) == 1:
            inv = pow(d, -1, n)
            return ((x * x + a * y * y) * inv % n, 2 * x * y * inv % n)


def power_signed(x, e, n, a):
    if e < 0:
        inv = pow(norm(x, n, a), -1, n)
        x = (x[0] * inv % n, -x[1] * inv % n)
        e = -e
    return power(x, e, n, a)


def ladder(n, a, torus, h, rng):
    assert h > 0
    two_part = h & -h
    y = power_signed(draw_base(n, a, torus, rng), h // two_part, n, a)
    for _ in range(two_part.bit_length()):
        d = gcd(n, y[0] - 1, y[1])
        if 1 < d < n:
            return d
        y = mul(y, y, n, a)
    return None


def inspect(n, a, left, right, cert):
    """Return None for clearance, (factor, None, None) or (n, is_torus, exponent)."""
    if gcd(cert.scalar, n) != 1 or norm(cert.torus, n, a) != 1:
        raise ValueError("the certificate bases must be units with the indicated norm")
    lbank, rbank = groups(left), groups(right)
    scalar_cohort = [(lbank.keys(), rbank.keys())]
    anti_cohorts = [(lbank[k], rbank[k]) for k in lbank.keys() & rbank.keys()]
    ring = QuadraticPolynomials(n, a, Work())
    for torus, z, cohorts in [(False, (cert.scalar, 0), scalar_cohort),
                              (True, cert.torus, anti_cohorts)]:
        coords = {}

        def value(e):
            if e not in coords:
                coords[e] = power_signed(z, e, n, a)
            return coords[e]

        for left_keys, right_keys in cohorts:
            for rows, columns in unequal_rectangles(left_keys, right_keys):
                terms = [ring.make([(-value(i)[0], -value(i)[1]), ONE]) for i in rows]
                while len(terms) > 1:
                    terms = [ring.mul(terms[k], terms[k+1]) if k+1 < len(terms) else terms[k]
                             for k in range(0, len(terms), 2)]
                values = ring.multipoint(terms[0], [value(j) for j in columns])
                for j, product_value in zip(columns, values):
                    g = gcd(n, norm(product_value, n, a))
                    if g == 1:
                        continue
                    if g < n:
                        return g, None, None
                    for i in rows:
                        diff = tuple(x-y for x,y in zip(value(i), value(j)))
                        g = gcd(n, norm(diff, n, a))
                        if 1 < g < n:
                            return g, None, None
                        if g == n:
                            return n, torus, abs(i-j)
                    raise ArithmeticError("a positive product had no positive leaf")
    return None


def factor_or_clear(n, a, left, right, rng, counters):
    if n < 3 or n % 2 == 0 or gcd(n, a) != 1:
        raise ValueError("expected an odd composite with unit radicand")
    while True:
        counters["trials"] += 1
        cert = Clearance(draw_base(n,a,False,rng)[0], draw_base(n,a,True,rng))
        outcome = inspect(n, a, left, right, cert)
        if outcome is None:
            counters["clear"] += 1
            return cert
        g, torus, h = outcome
        if g < n:
            counters["direct"] += 1
            return g
        g = ladder(n, a, torus, h, rng)
        if g is not None:
            counters["ladder"] += 1
            return g
        counters["retry"] += 1
