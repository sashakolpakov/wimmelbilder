"""Enumerate parent/coefficient laws before using the harmonic-product formula."""
from collections import Counter
from fractions import Fraction
import json
from math import gcd


def exact_quotient(numerator, denominator):
    remainder = numerator.copy()
    quotient = [0] * (len(remainder) - len(denominator) + 1)
    for degree in reversed(range(len(quotient))):
        lead = remainder[degree + len(denominator) - 1]
        quotient[degree] = lead
        for index, value in enumerate(denominator):
            remainder[degree + index] -= lead * value
    assert not any(remainder)
    return quotient


def vanishes_at_primitive_root(coefficients, cyclotomic):
    remainder = coefficients.copy()
    for degree in reversed(range(len(remainder) - len(cyclotomic) + 1)):
        lead = remainder[degree + len(cyclotomic) - 1]
        for index, value in enumerate(cyclotomic):
            remainder[degree + index] -= lead * value
    return not any(remainder)


def check(p, q):
    n = p * q
    # Phi_pq = (X^n-1)(X-1)/((X^p-1)(X^q-1)).
    numerator = [0] * (n + 2)
    numerator[0], numerator[1], numerator[n], numerator[n+1] = 1, -1, -1, 1
    denominator = [0] * (p + q + 1)
    denominator[0], denominator[p], denominator[q], denominator[-1] = 1, -1, -1, 1
    cyclotomic = exact_quotient(numerator, denominator)
    plus = [0] * p
    minus = [0] * q
    for point in range(p):
        plus[point**2 % p] += 1
    for point in range(q):
        minus[point**2 % q] += 1

    length = (2*n - 1).bit_length()
    h, r = 24*length, 5*length
    types = Counter()
    checks = Counter()
    for u in range(1, n):
        if gcd(u, n) != 1:
            continue
        differences = [0] * n
        for a in range(n):
            for b in range(n):
                s = (u*u + a*u + b) % n
                w = (u**4 + a*u*u + b) % n
                likelihood = plus[s % p] * plus[w % p] * minus[s % q]
                differences[(1+a+b-s) % n] += likelihood
        mass = sum(differences)
        types[u % p == 1, u % q == 1] += mass**h
        # A D=2 report multiplies this real Fourier coefficient by 1/2.
        cosine = [differences[d] + differences[-d % n] for d in range(n)]
        if u % q != 1:
            assert vanishes_at_primitive_root(cosine, cyclotomic)
            checks["generic_minus_character_zero"] += 1
        elif u % p == 1:
            cosine[0] -= 2*mass
            assert vanishes_at_primitive_root(cosine, cyclotomic)
            checks["both_coincident_character_one"] += 1
        else:
            checks["remaining_parent"] += 1
    total = sum(types.values())
    assert Fraction(types[True, True]+types[False, True], total) == Fraction(1, q-1)
    # The only unknown summand has nonnegative conditional score <= 2^r.
    reference = 1 + (Fraction(3, 2)**r-1) / (q-1)
    lower = (types[True, False] + types[False, False]
             + types[True, True]*Fraction(3, 2)**r) / total
    upper = lower + Fraction(types[False, True], total)*2**r
    assert max(abs(reference-lower), abs(upper-reference)) < Fraction(1, 16)
    for endpoint in (lower-Fraction(1, 4), upper+Fraction(1, 4)):
        closest = min(range(3, n), key=lambda j: abs(endpoint-1-(Fraction(3, 2)**r-1)/(j-1)))
        assert closest == q
    return {"plus": p, "minus": q, "parent_checks": dict(checks),
            "coefficient_parent_states": n*n*sum(checks.values())}


if __name__ == "__main__":
    fixtures = [(3, 5), (5, 3), (5, 7), (7, 5), (3, 11), (11, 3)]
    print(json.dumps([check(*pair) for pair in fixtures], indent=2))
