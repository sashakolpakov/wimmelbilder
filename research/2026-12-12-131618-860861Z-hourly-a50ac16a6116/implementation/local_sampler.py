"""Exact local draws with trial division on the rare cofactor branch."""
from math import gcd, isqrt, lcm
from secrets import SystemRandom

from sampler import canonical_test, ceil_div, divisors, factored_broad, trial_factors


def first_congruent(lower, residue, modulus):
    return lower + (residue - lower) % modulus


def factored_progression(start, width, modulus, residue, rng=None):
    """Uniform inclusive unit AP. Empty APs raise ValueError."""
    if not 1 <= width <= start or modulus < 1 or gcd(modulus, residue) != 1:
        raise ValueError("Require a unit class, positive modulus, and 1 <= width <= start")
    rng = SystemRandom() if rng is None else rng
    end = start + width
    first = first_congruent(start, residue, modulus)
    if first > end:
        raise ValueError("Empty arithmetic progression")
    cutoff = ceil_div(4 * modulus * end, width)
    if start <= 2 * cutoff**2:
        value = first + modulus * rng.randrange(1 + (end - first) // modulus)
        return value, trial_factors(value)
    bands = (width // modulus).bit_length()
    denominator = ceil_div(4 * (width + modulus), modulus)
    while True:
        base = 1 << rng.randrange(bands)
        core, core_factors = factored_broad(base, 2 * base - 1, rng)
        if core * modulus > width or gcd(core, modulus) != 1:
            continue
        offset_count = 1 + ceil_div(width, modulus * base)
        if rng.randrange(denominator) >= base * offset_count:
            continue
        class_r = residue * pow(core, -1, modulus) if modulus > 1 else 0
        lower = first_congruent(ceil_div(start, core), class_r, modulus)
        last = lower + modulus * rng.randrange(offset_count)
        if core * last > end or last < cutoff:
            continue
        accepted = canonical_test(core_factors, last, cutoff)
        if accepted is not None:
            _, factors = accepted
            return core * last, factors


def local_positive_attempt(t, start, width, modulus, residue, rng):
    """One proposal. The returned tuple is (w, factors, smaller operand)."""
    gap = t*t - start
    if not 1 <= width <= gap or 64*gap > start or modulus < 1 or gcd(residue, modulus) != 1:
        raise ValueError("Outside the positive sampling box")
    period = lcm(2, modulus)
    odd_class = residue % modulus
    if odd_class % 2 == 0:
        odd_class += modulus
    spread = isqrt(gap)
    smaller, sf = factored_progression(t-spread, spread, 1, 0, rng)
    if gcd(smaller, period) != 1:
        return None
    first = first_congruent(max(smaller + 1, ceil_div(start, smaller)),
                            odd_class * pow(smaller, -1, period), period)
    count = ceil_div(4*width, period * isqrt(start)) + 2
    last = first + (count-1)*period
    if last-first <= first:
        larger, lf = factored_progression(first, last-first, period, first, rng)
    else:
        # Reachable for finite test inputs outside the asymptotic resolution bound.
        larger = first + rng.randrange(count)*period
        lf = trial_factors(larger)
    value = smaller * larger
    if value > start + width or smaller + larger > 2*t or isqrt(value)**2 == value:
        return None
    factors = sorted(sf + lf)
    witnesses = sum(d*d < value and d + value//d <= 2*t for d in divisors(factors))
    if rng.randrange(witnesses) == 0:
        return value, factors, smaller
    return None
