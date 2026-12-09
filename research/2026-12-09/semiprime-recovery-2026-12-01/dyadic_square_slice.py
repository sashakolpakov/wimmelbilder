"""Count or select roots from a dyadically dilated block in a cyclic interval.

For odd N the block is z = w / d (mod N), 0 <= w < H, with d a power of two.
The multiplier a may be any signed odd unit. All arithmetic is exact.
"""

from math import gcd, isqrt


def ceil_div(numerator, denominator):
    return -((-numerator) // denominator)


def square_progressions(residue, exponent):
    """Express the roots modulo 2**exponent as at most four disjoint classes."""
    modulus = 1 << exponent
    residue %= modulus
    if residue == 0:
        return [(0, 1 << ((exponent + 1) // 2))]

    valuation = (residue & -residue).bit_length() - 1
    if valuation % 2:
        return []
    shift = valuation // 2
    odd = residue >> valuation
    target_bits = exponent - valuation
    roots = [1]
    for bits in range(1, target_bits):
        step = 1 << bits
        mask = 2 * step - 1
        roots = [candidate for root in roots for candidate in (root, root + step)
                 if (candidate * candidate - odd) & mask == 0]
        if not roots:
            break
    period = 1 << (exponent - shift)
    return [(root << shift, period) for root in roots]


def _check_window(modulus, width, height, multiplier):
    if modulus < 3 or modulus % 2 == 0:
        raise ValueError("the modulus must be odd and at least 3")
    if not 1 <= width <= modulus or not 0 <= height <= modulus:
        raise ValueError("width and height exceed the ring or are out of range")
    if gcd(multiplier, modulus) != 1:
        raise ValueError("multiplier must be a unit modulo the modulus")


def _sheet_runs(modulus, start, width, dilation, height, multiplier, progressions):
    """Intersect each square interval with the supplied roots modulo dilation²."""
    if height == 0:
        return

    start %= modulus
    denominator_squared = dilation**2
    inverse = pow(multiplier, -1, denominator_squared)
    square_max = (height - 1)**2
    bottom = denominator_squared * start
    top = denominator_squared * (start + width - 1)
    first_sheet = ceil_div(bottom - max(0, multiplier * square_max), modulus)
    last_sheet = (top - min(0, multiplier * square_max)) // modulus

    for sheet in range(first_sheet, last_sheet + 1):
        low, high = bottom - sheet * modulus, top - sheet * modulus
        if multiplier < 0:
            low, high = -high, -low
        lower_square = max(0, ceil_div(low, abs(multiplier)))
        upper_square = min(square_max, high // abs(multiplier))
        if lower_square > upper_square:
            continue
        first_w = isqrt(lower_square - 1) + 1 if lower_square else 0
        last_w = isqrt(upper_square)
        residue = -sheet * modulus * inverse
        for base, period in progressions(residue):
            first = first_w + (base - first_w) % period
            if first <= last_w:
                yield first, period, (last_w - first) // period + 1


def slice_runs(modulus, start, width, dilation, height, multiplier=1):
    """Yield (first w, spacing, number) for all hits of a*z² in the interval."""
    _check_window(modulus, width, height, multiplier)
    if dilation <= 0 or dilation & (dilation - 1):
        raise ValueError("dilation must be a positive power of two")
    if multiplier % 2 == 0:
        raise ValueError("multiplier must be an odd unit")
    bits = 2 * (dilation.bit_length() - 1)
    yield from _sheet_runs(modulus, start, width, dilation, height, multiplier,
                           lambda residue: square_progressions(residue, bits))


def slice_count(*args, **kwargs):
    return sum(length for _, _, length in slice_runs(*args, **kwargs))


def _root_at_rank(rank, modulus, dilation, runs):
    if rank < 0:
        raise IndexError("negative rank")
    for first, step, length in runs:
        if rank < length:
            return (first + rank * step) * pow(dilation, -1, modulus) % modulus
        rank -= length
    return None


def slice_select(rank, modulus, start, width, dilation, height, multiplier=1):
    """Return the modular root z at the given zero-based rank in run order."""
    runs = slice_runs(modulus, start, width, dilation, height, multiplier)
    root = _root_at_rank(rank, modulus, dilation, runs)
    if root is None:
        raise IndexError("rank exceeds number of hits")
    return root
