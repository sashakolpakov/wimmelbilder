"""Exact cyclic square-window probabilities for sums of discrete uniforms."""

from fractions import Fraction
from math import comb

from dyadic_square_slice import ceil_div, slice_runs


def _bucket_sum(first, step, length, side, repetitions, coefficients, bucket):
    """Sum the bounded-composition polynomial along one progression in a bucket."""
    degree = repetitions - 1
    values = []
    for index in range(min(length, repetitions)):
        w = first + index * step
        values.append(sum(
            coefficients[j] * comb(w - j * side + degree, degree)
            for j in range(bucket + 1)
        ))
    if length <= repetitions:
        return sum(values)

    # Summing the Newton forward series gives a binomial of order k+1.
    total = 0
    for k in range(repetitions):
        total += comb(length, k + 1) * values[0]
        values = [b - a for a, b in zip(values, values[1:])]
    return total


def _odd_numerator_runs(runs):
    """Select odd numerators u in each run and return progressions of (u-1)/2."""
    for first, step, count in runs:
        if step % 2 == 0:
            if first % 2:
                yield (first - 1) // 2, step // 2, count
        else:
            offset = 1 - first % 2
            if offset < count:
                yield (first + offset * step - 1) // 2, step, (count - offset + 1) // 2


def square_window_probability(modulus, start, width, dilation, side,
                              repetitions, multiplier=1, *, odd_numerators=False):
    """Return Pr[multiplier*(u/dilation)^2 is in the cyclic window] as a Fraction.

    W is the sum of repetitions independent draws uniform on range(side).
    The numerator u equals W by default and 1+2*W when odd_numerators is true.
    The window consists of the width residues starting at start modulo modulus.
    The dyadic chart requires odd modulus >= 3, a signed odd unit multiplier, a
    power-of-two dilation, 1 <= width <= modulus, and max(u) < modulus.
    Weight computation per chart run is polynomial in repetitions and the bit
    lengths of the parameters, including when a run has exponentially many hits.
    """
    if side < 1 or repetitions < 1:
        raise ValueError("side and repetitions must be positive")
    maximum_sum = repetitions * (side - 1)
    height = 2 * maximum_sum + 2 if odd_numerators else maximum_sum + 1
    if height > modulus:
        raise ValueError("the support height exceeds the modulus")
    runs = slice_runs(modulus, start, width, dilation, height, multiplier)
    if odd_numerators:
        runs = _odd_numerator_runs(runs)
    if side == 1:
        return Fraction(sum(length for _, _, length in runs))

    last_bucket = maximum_sum // side
    coefficients = [(-1)**j * comb(repetitions, j) for j in range(last_bucket + 1)]
    total = 0
    for first, step, count in runs:
        last = first + (count - 1) * step
        for bucket in range(first // side, last // side + 1):
            begin = max(0, ceil_div(bucket * side - first, step))
            end = min(count, ceil_div((bucket + 1) * side - first, step))
            if begin < end:
                total += _bucket_sum(first + begin * step, step, end - begin,
                                     side, repetitions, coefficients, bucket)
    return Fraction(total, side**repetitions)
