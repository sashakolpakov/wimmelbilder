"""Compile written minimum and pair-count sign queries on a balanced semiprime.

The native factor never enters compile_batch. Multipliers are supplied factored;
their factorizations and the distinct balanced semiprime promise are inputs.
The JSON CLI reads the schema illustrated in example-batch.json.
"""
import argparse
import json
from bisect import bisect_right
from fractions import Fraction
from itertools import pairwise
from math import gcd, isqrt


def ceildiv(a, b):
    return -(-a // b)


def ceil_sqrt_ratio(a, b):
    t = isqrt(a // b)
    return t + (b * t * t < a)


def sign(a):
    return (a > 0) - (a < 0)


def value(poly, p):
    a, b, c = poly
    return (a * p + b) * p + c


def sign_starts(poly, lo, hi):
    """Starts of constant-sign integer subintervals (redundancy allowed)."""
    a, b, _ = poly
    bounds = {lo, hi + 1}
    if a:
        bounds.add(min(max((-b) // (2 * a) + 1, lo), hi + 1))
    cuts = set(bounds)
    for first, stop in pairwise(sorted(bounds)):
        first_value, last_value = value(poly, first), value(poly, stop - 1)
        if sign(first_value) == sign(last_value):
            continue
        direction = 1 if first_value < last_value else -1
        for strict in (False, True):
            left, right = first, stop
            while left < right:
                m = (left + right) // 2
                v = direction * value(poly, m)
                if v > 0 or (not strict and v == 0):
                    right = m
                else:
                    left = m + 1
            cuts.add(left)
    return sorted(cuts)


def divisors(factors):
    terms = [1]
    seen = set()
    for prime, exponent in factors:
        if prime < 2 or exponent < 1 or prime in seen:
            raise ValueError("invalid supplied prime-power list")
        seen.add(prime)
        terms = [u * prime**e for u in terms for e in range(exponent + 1)]
    return sorted(terms)


def append_piece(pieces, start, data):
    if not pieces or pieces[-1][1] != data:
        pieces.append((start, data))


def min_pieces(n, k, ds, lo, hi):
    pure = min(n * b + k // b for b in ds)
    small = [b for b in ds if b * b <= k]
    # Equal values on a seam permit assigning the integer seam to the right.
    seams = [ceil_sqrt_ratio(n * d * e, k) for d, e in pairwise(small)]
    starts = sorted({lo, hi + 1} | {v for v in seams if lo < v <= hi})
    pieces = []
    for start, stop in pairwise(starts):
        b = small[bisect_right(seams, start)]
        mixed = (k // b, 0, n * b)
        delta = (mixed[0], -pure, mixed[2])
        cuts = sign_starts(delta, start, stop - 1)
        for left in cuts[:-1]:
            chosen = mixed if value(delta, left) <= 0 else (0, pure, 0)
            append_piece(pieces, left, chosen)
    return pieces


def count_pieces(n, k, ds, j, lo, hi):
    if j < 0 or gcd(n, k) != 1:
        raise ValueError("counts require nonnegative j and gcd(n,k)=1")
    pure = sum(n * b + k // b <= 2 * j for b in ds)
    disc = j * j - n * k
    if disc < 0:
        return [(lo, (0, 0, 0))]
    r = isqrt(disc)
    events = {lo: 0, hi + 1: 0}
    for a in ds:
        left = max(lo, ceildiv(j - r, a))
        right = min(hi, (j + r) // a)
        if left <= right:
            events[left] = events.get(left, 0) + 1
            events[right + 1] = events.get(right + 1, 0) - 1
    pieces = []
    count = pure
    for start, increment in sorted(events.items()):
        count += increment
        if start <= hi:
            append_piece(pieces, start, (0, count, 0))
    return pieces


def frac(x):
    return Fraction(*x) if isinstance(x, (list, tuple)) else Fraction(x)


def compile_batch(n, multipliers, queries, ratio=2):
    """Return every maximal inclusive integer interval with constant transcript."""
    if n < 3 or ratio < 1 or isqrt(n)**2 == n:
        raise ValueError("expected positive nonsquare n and ratio >=1")
    lo, hi = max(2, ceil_sqrt_ratio(n, ratio)), isqrt(n)
    if lo > hi:
        return []
    ds = {key: divisors(v) for key, v in multipliers.items()}
    cache = {}
    responses = []
    for query in queries:
        weighted = {}
        for term in query['terms']:
            key = term['key']
            kind = term['kind']
            tag = (key, kind, term.get('j'))
            weighted[tag] = weighted.get(tag, 0) + frac(term.get('weight', 1))
            if tag not in cache:
                d = ds[key]
                if kind == 'min':
                    pieces = min_pieces(n, d[-1], d, lo, hi)
                elif kind == 'count':
                    pieces = count_pieces(n, d[-1], d, term['j'], lo, hi)
                else:
                    raise ValueError("expected min or count")
                cache[tag] = ([p for p, _ in pieces], [v for _, v in pieces])
        components = [(cache[tag], weight) for tag, weight in weighted.items() if weight]
        bounds = {lo, hi + 1}
        for ((starts, _), _) in components:
            bounds.update(starts)
        response = []
        for start, stop in pairwise(sorted(bounds)):
            poly = [0, -frac(query.get('threshold', 0)), 0]
            for (starts, values), weight in components:
                v = values[bisect_right(starts, start) - 1]
                for i in range(3):
                    poly[i] += weight * v[i]
            for left in sign_starts(poly, start, stop - 1)[:-1]:
                append_piece(response, left, sign(value(poly, left)))
        responses.append(([p for p, _ in response], [v for _, v in response]))
    joint = []
    bounds = {lo, hi + 1}
    for starts, _ in responses:
        bounds.update(starts)
    for start in sorted(bounds)[:-1]:
        signs = tuple(vals[bisect_right(starts, start) - 1] for starts, vals in responses)
        append_piece(joint, start, signs)
    return [(start, stop - 1, signs) for (start, signs), (stop, _) in
            pairwise(joint + [(hi + 1, None)])]


def verified_replay(n, runs, callback):
    """Run a bounded decoder on every realized relaxed transcript and verify proposals."""
    found = set()
    for signs in sorted({signs for _, _, signs in runs}):
        for d in callback(signs):
            if isinstance(d, int) and 1 < d < n and n % d == 0:
                found.add(d)
    return sorted(found)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=argparse.FileType('r'))
    args = parser.parse_args()
    data = json.load(args.input)
    result = compile_batch(data['n'], data['multipliers'], data['queries'], data.get('ratio', 2))
    print(json.dumps(result, indent=2))
