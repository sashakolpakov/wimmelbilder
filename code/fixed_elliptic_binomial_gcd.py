"""Compute gcd(N, B_H) for the fixed elliptic central-binomial sequence.

Run python3 code/fixed_elliptic_binomial_gcd.py N H from the repository root.
The only external Python dependency is python-flint. The algorithm and cost
are given in "Evaluating elliptic binomial gcds and splitting at random indices":
https://github.com/sashakolpakov/wimmelbilder/blob/b2cab0e36fe693a256443b8acc0f1f2dd6fdd8d4/research/2026-12-12-013005-952752Z-hourly-a47779896a9c/evaluating-elliptic-binomial-gcds-and-splitting-at-random-indices.md
"""
import argparse
from fractions import Fraction
from math import gcd, isqrt

from flint import fmpz_mod_poly_ctx

from fixed_elliptic_division_polynomials import psi_at


# (p, first depth-one index, first depth-two index, valuation there)
EXCEPTIONAL = ((2, 2, 2, 4), (3, 2, 6, 2), (5, 1, 5, 2), (7, 6, 42, 2),
               (11, 2, 22, 2), (13, 2, 26, 2), (17, 2, 34, 2), (29, 1, 29, 2))
ABSCISSA = Fraction(144**2, 145**2)


def product_tree(factors):
    while len(factors) > 1:
        paired = [factors[i] * factors[i + 1] for i in range(0, len(factors) - 1, 2)]
        if len(factors) % 2:
            paired.append(factors[-1])
        factors = paired
    return factors[0]


def carry(index, period):
    return (2 * index) // period - 2 * (index // period)


def remove_power(n, p):
    exponent = 0
    while n % p == 0:
        n //= p
        exponent += 1
    return n, exponent


def order_at_most(modulus, limit):
    """Decide whether a local order is at most limit without knowing any prime base."""
    if limit == 0:
        return False
    step = isqrt(limit - 1) + 1
    width = 2 * step + 1
    blocks = (limit - step) // width
    centers = range(2 * step + 1, 2 * step + 1 + blocks * width, width)
    babies = range(1, step + 1)
    tail = range(step + blocks * width + 1, limit + 1)
    psi = psi_at(modulus)
    for indices in (babies, centers, tail):
        if any(gcd(psi(i), modulus) > 1 for i in indices):
            return True
    if not blocks:
        return False
    x = ABSCISSA.numerator * pow(ABSCISSA.denominator, -1, modulus) % modulus

    def abscissa(i):
        return (x - psi(i - 1) * psi(i + 1) * pow(psi(i), -2, modulus)) % modulus

    # An abscissa match at a center g detects either g-i or g+i in its block.
    var = fmpz_mod_poly_ctx(modulus).gen()
    poly = product_tree([var - abscissa(i) for i in babies])
    values = poly.multipoint_evaluate([abscissa(i) for i in centers])
    return any(gcd(int(v), modulus) > 1 for v in values)


def factorial_nonunit(modulus, limit):
    if limit >= modulus:
        return True
    if limit < 2:
        return False
    step = isqrt(limit - 1) + 1
    var = fmpz_mod_poly_ctx(modulus).gen()
    poly = product_tree([var + i for i in range(1, step + 1)])
    end = limit // step * step
    values = poly.multipoint_evaluate(list(range(0, end, step)))
    return (any(gcd(int(v), modulus) > 1 for v in values)
            or any(gcd(j, modulus) > 1 for j in range(end + 1, limit + 1)))


def first_true(predicate, limit):
    if limit < 1:
        return None
    low, high = 0, 1
    while not predicate(high):
        if high == limit:
            return None
        low, high = high, min(2 * high, limit)
    while high - low > 1:
        mid = (high + low) // 2
        if predicate(mid):
            high = mid
        else:
            low = mid
    return high


def binomial_gcd(modulus, index):
    """Return the full gcd, including its repeated prime powers."""
    if modulus < 2 or index < 1:
        raise ValueError("N must be at least 2 and H at least 1")
    result = 1
    for p, first, second, gamma in EXCEPTIONAL:
        modulus, exponent = remove_power(modulus, p)
        if not exponent:
            continue
        valuation = carry(index, first) + (gamma - 1) * carry(index, second)
        period = second * p
        while period <= 2 * index:
            valuation += carry(index, period)
            period *= p
        result *= p**min(exponent, valuation)

    while modulus > 1:
        # Hasse gives h_p <= p+1+2 sqrt(p) at every remaining prime p.
        order_limit = min(2 * index, modulus + 1 + 2 * (isqrt(modulus) + 1))
        order = first_true(lambda t: order_at_most(modulus, t), order_limit)
        if order is None:
            break
        psi_h = psi_at(modulus)(order)
        # Retain the full powers of all primes of this same minimal order.
        cohort = gcd(modulus, psi_h)
        while (enlarged := gcd(modulus, cohort**2)) != cohort:
            cohort = enlarged

        k = index // order
        first_carry = carry(index, order)
        n = 2 * k + first_carry
        local = gcd(cohort, psi_h) if first_carry else 1
        # local includes the initial valuation. Add the valuations of n!/(k!)².
        remaining = cohort
        while remaining > 1:
            # The least prime divisor cannot exceed the remaining modulus.
            p = first_true(lambda t: factorial_nonunit(remaining, t), min(n, remaining))
            if p is None:
                break
            remaining, cap = remove_power(remaining, p)
            local, valuation = remove_power(local, p)
            power = p
            while power <= n:
                valuation += n // power - 2 * (k // power)
                power *= p
            local *= p**min(valuation, cap)
        result *= local
        modulus //= cohort
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int)
    parser.add_argument("H", type=int)
    args = parser.parse_args()
    if args.N < 2 or args.H < 1:
        parser.error("N must be at least 2 and H at least 1")
    print(binomial_gcd(args.N, args.H))
