"""Two fixed-upper native gap residues at one common quantile."""
from fractions import Fraction
from math import gcd, isqrt, lcm
from random import SystemRandom


def _record(stats, name):
    if stats is not None:
        stats[name] = stats.get(name, 0) + 1


def _prime_test(n):
    from flint import fmpz
    return bool(fmpz(n).is_prime())


def _first_factor(n, limit, start=2):
    return next((u for u in range(start, min(isqrt(n), limit) + 1) if n % u == 0), None)


def _trial_backend(n):
    return _first_factor(n, isqrt(n)) or n


def _lower(n, p):
    next_u = p if p >= 5 else next(u for u in range(4, 10) if 3 * n % u == 0)
    return n // p, 3 * n // next_u


def _known_draw(n, m, p, rng):
    lo1, lo3 = _lower(n, p)
    period = lcm(n - lo1, n - lo3)
    z = rng.randrange(period)
    return ((lo1 + (n - lo1) * z // period) % m,
            (lo3 + (n - lo3) * z // period) % m)


def _positive_ap_sum(intercept, step, count):
    first_positive = min(count, max(0, (-intercept) // step + 1))
    terms = count - first_positive
    return terms * (intercept + first_positive * step) + step * terms * (terms - 1) // 2


def cell_mass(n, p, m, c1, c3):
    """Joint probability given the actual least prime p>=5."""
    P = p - 1
    q = n // p
    g = gcd(2, m)
    step_j = m // g
    total = 0
    for d in (-2, -1, 0):
        rhs = 2 * q + d - (c3 - c1)
        if rhs % g:
            continue
        first_j = ((rhs // g) * pow(2 // g, -1, step_j)) % step_j
        for j in range(first_j, m, step_j):
            j_count = max(0, (q - 1 - j) // m + 1)
            k = (c1 - q - P * j) % m
            k_count = max(0, (P - 1 - k) // m + 1)
            def clipped_sum(shift):
                base = shift + 2 * k
                return (_positive_ap_sum(base, 2 * m, k_count) -
                        _positive_ap_sum(base - (P - 2), 2 * m, k_count))
            total += j_count * (clipped_sum((d + 1) * P) - clipped_sum(d * P))
    return Fraction(total, q * P * (P - 2))


def _coin_in_prefix(prob, prefix, scale, rng):
    remainder = prob * scale - prefix
    if remainder <= 0:
        return False
    if remainder >= 1:
        return True
    return rng.randrange(remainder.denominator) < remainder.numerator


def proposal_coin(n, m, cell, prefix, scale, rng, lower=None, factor_backend=None, stats=None):
    """Test one registered prefix after a p>40m or p>=lower>=40m guard."""
    half = scale // 2
    distance = max(half - prefix - 1, prefix - half, 0)
    if lower is not None:
        if lower * distance > 10 * m * scale:
            _record(stats, "promised_reference_coin")
            return prefix < half
        _record(stats, "promised_open_coin")
        p = (factor_backend or _trial_backend)(n)
    else:
        limit = (10 * m * scale // distance + 1) if distance else isqrt(n)
        p = _first_factor(n, limit, start=40 * m + 1)
        if p is None:
            _record(stats, "bare_reference_coin")
            return prefix < half
        _record(stats, "bare_open_coin")
    prob = m * m * cell_mass(n, p, m, *cell) / 2
    return _coin_in_prefix(prob, prefix, scale, rng)


def sample(n, m, rng=None, *, lower=None, factor_backend=None, prime_test=None, stats=None):
    """Return both genuine residues. Optional lower must be <= the least prime.

    factor_backend(n) must return the least prime factor on its calls; the
    default is trial division. Supply a verified full-factor backend adapted to
    return min(primes) to obtain its corresponding promised-work bound.
    """
    if n < 2 or m < 1 or lower is not None and lower < 1:
        raise ValueError("positive modulus m, n >= 2, and a positive lower bound required")
    rng = rng if rng is not None else SystemRandom()
    p = 2 if n % 2 == 0 else 3 if n % 3 == 0 else None
    if p is None and (prime_test or _prime_test)(n):
        p = n
    if p is None and (lower is None or lower < 40 * m):
        p = _first_factor(n, 40 * m)
    if p is not None:
        _record(stats, "direct_known")
        return _known_draw(n, m, p, rng)
    usable_lower = lower if lower is not None and lower >= 40 * m else None
    scale = 1 << (2 * n.bit_length() + 4)
    while True:
        cell = rng.randrange(m), rng.randrange(m)
        prefix = rng.randrange(scale)
        if proposal_coin(n, m, cell, prefix, scale, rng, usable_lower, factor_backend, stats):
            return cell
