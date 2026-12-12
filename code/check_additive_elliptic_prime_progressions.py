"""Finite checks for the norm-two elliptic progression sampler (Python standard library)."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod
import json


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def root_table(q):
    roots = defaultdict(list)
    for x in range(q):
        if gcd(x, q) == 1:
            roots[x * x % q].append(x)
    return roots


def circle(q, roots):
    return [(x, y) for u, xs in roots.items()
            for x in xs for y in roots.get((2 - u) % q, ())]


def record(x, y, xp, z, n):
    c = xp * pow(x, -1, n) % n
    u = xp * xp % n
    v = c * c * x * y * z % n
    assert (v * v - u * (u - 2) * (u - 2 * c * c)) % n == 0
    return (c, u, v)


def local_check(p):
    counts = Counter()
    fibers = defaultdict(set)
    points = circle(p, root_table(p))
    for x, y in points:
        for xp, z in points:
            if (xp * xp - x * x) % p:
                counts[x * x % p] += 1
                fibers[record(x, y, xp, z, p)].add((x, y))
    assert len(set(counts.values())) == 1
    for choices in fibers.values():
        assert len(choices) == 4
        assert len({x for x, y in choices}) == len({y for x, y in choices}) == 2
    return dict(prime=p, addresses=len(counts), records=len(fibers),
                rows_per_address=next(iter(counts.values())))


def recover(u, n):
    first, second = (n, 0), (u, 1)
    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1]
    while True:
        if dot(first, first) > dot(second, second):
            first, second = second, first
        norm = dot(first, first)
        coefficient = (2 * dot(first, second) + norm) // (2 * norm)
        if coefficient == 0:
            return first if first[1] > 0 else (-first[0], -first[1])
        second = tuple(b - coefficient * a for a, b in zip(first, second))


def crt(values, moduli):
    n = prod(moduli)
    return sum(v * (n // q) * pow(n // q, -1, q)
               for v, q in zip(values, moduli)) % n


def composite_check(factors):
    moduli = [p ** e for p, e in factors]
    n = prod(moduli)
    t = isqrt(n) // 4
    primes = [a for a in range(t // 2 + 1, t + 1) if a % 8 == 3 and prime(a) and gcd(a, n) == 1]
    colors = {a: tuple(pow(a, (p - 1) // 2, p) for p, e in factors) for a in primes}
    eligible = []
    addresses = set()
    for b in primes:
        for a in primes:
            ell = 2 * b - a
            if a >= b or colors.get(ell) != colors[b] or colors[a] != colors[b]:
                continue
            u = a * pow(b, -1, n) % n
            assert recover(u, n) == (a, b)
            assert u not in addresses
            addresses.add(u)
            eligible.append((a, b, ell))
    assert eligible
    a, b, ell = eligible[0]
    u = a * pow(b, -1, n) % n
    local_choices = []
    for (p, _), q in zip(factors, moduli):
        roots = root_table(q)
        xs, ys = roots[u % q], roots[(2 - u) % q]
        x, y = xs[0], ys[0]
        xp, z = next((s, v) for s, v in circle(q, roots) if (s*s - x*x) % p)
        c, _, _ = record(x, y, xp, z, q)
        choices = [(xx, yy, c * xx % q, z * x * y * pow(xx * yy, -1, q) % q)
                   for xx, yy in product(xs, ys)]
        local_choices.append(choices)
    pairs, records, split = set(), set(), 0
    for rows in product(*local_choices):
        x, y, xp, z = (crt(column, moduli) for column in zip(*rows))
        assert (b*x*x - a) % n == (b*y*y - ell) % n == 0
        pairs.add((x, y))
        records.add(record(x, y, xp, z, n))
    assert len(records) == 1 and len(pairs) == 4 ** len(factors)
    ref_x, ref_y = min(pairs)
    ref = ref_x * pow(ref_y, -1, n) % n
    for x, y in pairs:
        g = gcd(x * pow(y, -1, n) - ref, n)
        split += 1 < g < n
    assert split * 2 ** len(factors) == (2 ** len(factors) - 2) * len(pairs)
    return dict(N=n, T=t, prime_pool=len(primes), triples=len(eligible),
                example=eligible[0], joint_root_pairs=len(pairs),
                distinct_signed_records=len(records), different_fiber_pairs_splitting=split)


if __name__ == "__main__":
    print(json.dumps({"finite_prime_checks": [local_check(p) for p in (53, 59, 61)],
                      "composite_checks": [composite_check(f) for f in (
                          ((10007, 1), (10009, 1)), ((103, 2), (10009, 1)))]},
                     indent=2))
