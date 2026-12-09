"""Reference checks for the parity path and its factor-free partial sampler."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt
from random import Random


def sample_partial(n, cutoff, precision, rng, *, pair=None):
    """Sample the comparison transcript. Use an exact flag for pairs on full cycles.

    cutoff is the number of possible hidden prefix endpoints. precision is the
    power of two used for the low site bits. Return None on rejection. The
    three-register result uses the uniform-odd comparison law in the note.
    """
    if n < 3 or n % 2 == 0 or cutoff < 1:
        raise ValueError("expected odd n and a positive cutoff range")
    if precision < 2 or precision & (precision - 1):
        raise ValueError("precision must be a power of two of at least 2")
    modulus = 1 << (4 * cutoff).bit_length()
    if precision > modulus // 2:
        raise ValueError("precision exceeds the scale recoverable from the marks")
    if pair is not None and pair not in ((0, 1), (0, 2), (1, 2)):
        raise ValueError("select two registers from the two marks and the leaf")

    if pair is not None and cutoff % n == 0:
        sign = 1 if n % 4 == 1 else -1
        accept = rng.randrange(2 * n) < n - sign
    else:
        accept = rng.randrange(2) == 1
    if not accept:
        return None

    offset = rng.randrange(modulus)
    scale = 2 * rng.randrange(modulus // 2) + 1
    marks = (offset, (offset + 2 * scale) % modulus)
    if pair == (0, 1):
        return marks
    if pair is not None:
        return marks[pair[0]], (marks[pair[0]] + scale) % modulus
    site = 2 * rng.randrange(precision // 2) + 1
    return *marks, (offset + scale * site) % precision


def selected_site(sites):
    """Select the leaf of the odd-child descent from explicit reference sites."""
    if len(sites) % 2 == 0:
        return None
    remaining = list(sites)
    bit = 1
    while len(remaining) > 1:
        upper = [w for w in remaining if w & bit]
        if len(upper) % 2:
            remaining = upper
        else:
            remaining = [w for w in remaining if not w & bit]
        bit *= 2
    return remaining[0]


def near_relation_factor(n, height, distance):
    """Find any factor from |j*p-k*q| <= distance, 1 <= j,k <= height."""
    for j in range(1, height + 1):
        for k in range(1, j + 1):
            base = 4 * j * k * n
            low = isqrt(base - 1) + 1
            high = isqrt(base + distance**2)
            for total in range(low, high + 1):
                gap = isqrt(total * total - base)
                if gap * gap != total * total - base:
                    continue
                for numerator in (total - gap, total + gap):
                    divisor, rem = divmod(numerator, 2 * j)
                    if rem == 0 and 1 < divisor < n and n % divisor == 0:
                        return divisor
    return None


def screen_short_cutoff(n, cutoff, precision, inverse_error):
    """Return a factor or certify the uniform comparison at the short cutoff.

    Raises ValueError when these explicit finite size estimates do not apply.
    The caller can handle finitely many such sizes separately in the theorem's
    asymptotic regime. Use sample_partial only after a successful screen.
    """
    if cutoff < 1 or precision < 2 or precision & (precision - 1) or inverse_error < 2:
        raise ValueError("invalid cutoff, power-of-two precision, or inverse error")
    height = 64 * precision * inverse_error
    numerator = 64 * n * precision**2 * (1 + height.bit_length()) * inverse_error
    distance = (numerator + cutoff - 1) // cutoff
    small_p_error_numerator = inverse_error * distance * precision * (distance * cutoff + 2 * n)
    if (cutoff < 8 * inverse_error * (1 + isqrt(n)) * precision or
            small_p_error_numerator > n * cutoff):
        raise ValueError("the explicit size estimates do not certify this cutoff")
    return near_relation_factor(n, height, distance)


def raw_low_law(n, precision):
    """Count actual transcripts for a whole precision*n range, by literal gcd."""
    counts = Counter()
    odd_classes = set()
    for j in range(precision * n):
        value = selected_site(odd_classes)
        counts[value] += 1
        site = 2 * j + 1
        if 1 < gcd(site, n) < n:
            odd_classes.symmetric_difference_update([site % precision])
    return counts


def check():
    assert near_relation_factor(1009 * 1511, 3, 5) in (1009, 1511)
    trials = 0
    largest_tv = Fraction()
    for p, q in combinations((3, 5, 7, 11, 13, 17, 19), 2):
        n = p * q
        for precision in (2, 4, 8, 16, 32):
            counts = raw_low_law(n, precision)
            size = n * precision
            sign = 1 if n % 4 == 1 else -1
            assert sum(counts.values()) == size
            assert counts[None] == precision * (n + sign) // 2
            deviation = abs(Fraction(counts[None], size) - Fraction(1, 2))
            for site in range(1, precision, 2):
                deviation += abs(Fraction(counts[site], size) - Fraction(1, precision))
            tv = deviation / 2
            assert tv <= Fraction(precision**2, 8 * n)
            largest_tv = max(largest_tv, tv)
            trials += size
    print(f"Exact admission and variation checked at {trials:,} prefix endpoints "
          f"over 105 modulus/precision pairs; largest observed TV {float(largest_tv):.5f}")

    n, cutoff, modulus = 15, 15, 64
    pair_laws = None
    verified = 0
    for j in range(cutoff):
        sites = [w for w in range(1, 2 * j, 2) if 1 < gcd(w, n) < n]
        w = selected_site(sites)
        if w is None:
            continue
        tables = [Counter() for _ in range(3)]
        for a in range(1, modulus, 2):
            for b in range(modulus):
                y0, y2 = b, (b + 2 * a) % modulus
                ys = selected_site([(a * s + b) % modulus for s in sites])
                assert ys == (a * w + b) % modulus
                ahat = ((y2 - y0) % modulus) // 2
                decoded = (ys - y0) * pow(ahat, -1, modulus // 2) % (modulus // 2)
                assert decoded == w and 1 < gcd(decoded, n) < n
                for table, obs in zip(tables, ((y0, y2), (y0, ys), (y2, ys))):
                    table[obs] += 1
                verified += 1
        if pair_laws is None:
            pair_laws = tables
        else:
            assert pair_laws == tables
    assert len(pair_laws[0]) == modulus * modulus // 4
    assert all(len(t) == modulus * modulus // 2 for t in pair_laws[1:])
    assert all(len(set(t.values())) == 1 for t in pair_laws)
    print(f"Every pair had the predicted exact law; all {verified:,} admitted "
          "full registrations returned a proper divisor")
    rng = Random(7572)
    for pair in (None, (0, 1), (0, 2), (1, 2)):
        for _ in range(64):
            record = sample_partial(n, cutoff, 4, rng, pair=pair)
            if record is not None:
                assert len(record) == (3 if pair is None else 2)


if __name__ == "__main__":
    check()
