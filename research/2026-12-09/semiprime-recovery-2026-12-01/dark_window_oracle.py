"""Known-factor fixture for the mean parity of an anonymous dark window.

A site divisible by either supplied prime is dark, including a multiple of
both, which counts once. Only the start is averaged. After reducing the
width modulo 2*p*q, at most four Euclidean floor-moment evaluations take
O(log(p*q)) steps each on integers of O(log(p*q)) bits.
"""

from fractions import Fraction
from math import gcd
from operator import index


def _floor_moments(n: int, modulus: int, slope: int, offset: int) -> tuple[int, int, int]:
    """Return sum(f), sum(i*f), sum(f*f) for f=floor((slope*i+offset)/modulus), 0<=i<n."""
    if n == 0:
        return 0, 0, 0

    steps = []
    while True:
        linear, slope = divmod(slope, modulus)
        constant, offset = divmod(offset, modulus)
        height = (slope * (n - 1) + offset) // modulus
        steps.append((n, linear, constant, height))
        if height == 0:
            break

        # The first index with reduced floor >= j+1 is itself a floor
        # with numerator modulus*j + modulus-offset+slope-1.
        n, modulus, slope, offset = height, slope, modulus, modulus - offset + slope - 1

    total = weighted = squared = 0
    for n, linear, constant, height in reversed(steps):
        sum_i = n * (n - 1) // 2
        sum_i_squared = sum_i * (2 * n - 1) // 3

        # Sum the layers above their first indices. Their contributions
        # to f^2 use the odd weights 1,3,...,2*height-1.
        reduced_total = n * height - total
        reduced_weighted = sum_i * height - (squared - total) // 2
        reduced_squared = n * height**2 - 2 * weighted - total

        total = reduced_total + linear * sum_i + constant * n
        weighted = reduced_weighted + linear * sum_i_squared + constant * sum_i
        squared = (
            reduced_squared
            + 2 * (linear * reduced_weighted + constant * reduced_total)
            + linear**2 * sum_i_squared
            + 2 * linear * constant * sum_i
            + constant**2 * n
        )
    return total, weighted, squared


def _sum_periodic_prefix(n: int, p: int, offset: int, q: int, b: int) -> int:
    """Sum, for i<n, the counts of y in [0,p*i+offset) with y mod q < b."""
    total, weighted, squared = _floor_moments(n, q, p, offset)
    shifted_total, shifted_weighted, shifted_squared = _floor_moments(n, q, p, offset + q - b)

    # For z=p*i+offset, F=floor(z/q) and I=1[z mod q >= b], the
    # shifted floor is F+I. The prefix count is b*F + min(z-q*F,b).
    count_indicator = shifted_total - total
    sum_i_indicator = shifted_weighted - weighted
    sum_floor_indicator = (shifted_squared - squared - count_indicator) // 2
    sum_z = p * (n * (n - 1) // 2) + offset * n
    return (
        sum_z + (b - q) * total
        + (b - offset) * count_indicator - p * sum_i_indicator
        + q * sum_floor_indicator
    )


def exact_mean(p: int, q: int, width: int) -> Fraction:
    """Average (-1)^dark_count exactly over all p*q starts.

    p and q are supplied distinct odd primes. The same calculation works
    for any coprime odd periods >1 when dark means divisible by either.
    Widths outside [0,p*q) use the exact signed periodic extension; on
    negative lags this equals the mean at the absolute width.
    """
    p, q, width = index(p), index(q), index(width)
    if min(p, q) <= 1 or p % 2 == 0 or q % 2 == 0 or gcd(p, q) != 1:
        raise ValueError("p and q must be coprime odd integers greater than one")

    period = p * q
    cycles, m = divmod(width, period)
    p_blocks, a = divmod(m, p)
    q_blocks, b = divmod(m, q)
    sign = -1 if (cycles + p_blocks + q_blocks) % 2 else 1

    # With start x+1, reverse the position to y=period-1-x. For each
    # prime the extra multiple occurs on y mod p < a or y mod q < b.
    # The shared multiple of period occurs exactly on y < m.
    whole = (p - 2 * a) * (q - 2 * b)
    p_hits = (p_blocks + 1) * a
    q_hits = (q_blocks + 1) * b
    joint = 0
    if a and b:
        # Exactly p_blocks+1 intervals [i*p,i*p+a) lie in [0,m):
        # the last ends at m. Sum their intersections with the q-window.
        blocks = p_blocks + 1
        joint = (
            _sum_periodic_prefix(blocks, p, a, q, b)
            - _sum_periodic_prefix(blocks, p, 0, q, b)
        )
    prefix = m - 2 * (p_hits + q_hits) + 4 * joint
    return Fraction(sign * (whole - 2 * prefix), period)
