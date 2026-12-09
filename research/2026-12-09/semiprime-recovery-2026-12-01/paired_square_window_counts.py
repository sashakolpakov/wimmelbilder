"""Exact filtered root counts in rational-grid triangular windows.

The input modulus N is promised to be an odd squarefree semiprime. Physical
roots are the integers 0 <= z < N. Keep a root when the nearest integer to
z²/N is zero or its squarefree part is at most max_kernel. For column t, the
ordinary and twisted sums count roots at t+m*j and d*(t+m*j), respectively,
with weight B-|j| for |j|<B. Their sum is twice the filtered root average.
"""

from dataclasses import dataclass
from math import gcd, isqrt

from square_window_lifts import square_window_lifts


@dataclass(frozen=True)
class SquareColumns:
    ordinary: tuple[int, ...]
    twisted: tuple[int, ...]

    @property
    def twice_average(self) -> tuple[int, ...]:
        return tuple(a + b for a, b in zip(self.ordinary, self.twisted))


def _jacobi(a: int, n: int) -> int:
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def _add_scales(
    columns: list[int], width: int, twist: int, residual: int, limit: int
) -> None:
    """Add scales c with offset residual*c²/twist = t + m*j in the window."""
    m = len(columns)
    positive = (residual > 0) == (twist > 0)
    last_offset = m * width - 1 if positive else m * (width - 1)
    limit = min(limit, isqrt(last_offset * abs(twist) // abs(residual)))
    period = m * abs(twist)
    for first in range(1, min(period, limit) + 1):
        numerator = residual * first * first
        if numerator % twist:
            continue
        t = (numerator // twist) % m
        count = 1 + (limit - first) // period
        # Sum (first + period*i)² for 0 <= i < count without expanding roots.
        sum_squares = (count * first * first
                       + first * period * count * (count - 1)
                       + period * period * count * (count - 1) * (2 * count - 1) // 6)
        sum_j = (residual * sum_squares // twist - count * t) // m
        # The offsets have a common sign, hence so do their floor quotients j.
        columns[t] += count * width - abs(sum_j)


def paired_square_columns(
    modulus: int, grid: int, width: int, twist: int, max_kernel: int
) -> SquareColumns:
    """Return both integer columns for grid m=s², s an odd prime, and width B."""
    if modulus < 3 or modulus % 2 == 0 or isqrt(modulus) ** 2 == modulus:
        raise ValueError("modulus must be odd and nonsquare (squarefree semiprime promised)")
    if grid < 9:
        raise ValueError("grid must be the square of an odd prime")
    s = isqrt(grid)
    if s * s != grid or s % 2 == 0 or any(s % j == 0 for j in range(3, isqrt(s) + 1, 2)):
        raise ValueError("grid must be the square of an odd prime")
    if gcd(grid, modulus) != 1 or _jacobi(twist, modulus) != -1:
        raise ValueError("grid must be a unit and twist must have Jacobi symbol -1")
    if width < 1 or max_kernel < 0 or 2 * abs(twist) * grid * width >= modulus:
        raise ValueError("need B >= 1, max_kernel >= 0, and 2*|d|*m*B < N")

    # Each admissible offset has a unique lift in the centered interval.
    aperture = abs(twist) * (grid * width - 1)
    ordinary = [0] * grid
    twisted = [0] * grid
    ordinary[0] = twisted[0] = width  # z=0 occurs once in each arm.
    for columns, d in ((ordinary, 1), (twisted, twist)):
        _add_scales(columns, width, d, 1, isqrt(aperture))  # positive roots with quotient zero
    for family in square_window_lifts(modulus, max_kernel, centered_width=aperture):
        for columns, d in ((ordinary, 1), (twisted, twist)):
            _add_scales(columns, width, d, family.t0, family.max_multiplier)
    return SquareColumns(tuple(ordinary), tuple(twisted))


def _self_test() -> None:
    cases = entries = 0
    for n in (35, 143, 221, 323, 899, 1517, 4757):
        for limit in (0, 1, 6, 31):
            # Independent reference enumerates every physical root and its quotient.
            allowed = {0}
            for u in range(1, min(limit, n - 1) + 1):
                if all(u % (a * a) for a in range(2, isqrt(u) + 1)):
                    allowed.update(u * v * v for v in range(1, isqrt((n - 1) // u) + 1))
            roots = [0] * n
            for z in range(n):
                if (z * z + n // 2) // n in allowed:
                    roots[z * z % n] += 1
            for m in (9, 25, 49):
                for d in (-5, -3, -2, -1, 2, 3, 5):
                    if gcd(m, n) != 1 or _jacobi(d, n) != -1:
                        continue
                    last = (n - 1) // (2 * abs(d) * m)
                    for b in sorted({1, 2, 3, last}):
                        if not 1 <= b <= last:
                            continue
                        got = paired_square_columns(n, m, b, d, limit)
                        for multiplier, columns in ((1, got.ordinary), (d, got.twisted)):
                            expected = tuple(
                                sum((b - abs(j)) * roots[multiplier * (t + m * j) % n]
                                    for j in range(1 - b, b))
                                for t in range(m)
                            )
                            assert expected == columns, (n, m, b, d, limit, multiplier)
                            entries += m
                        cases += 1
    print(f"Verified {cases} parameter sets and {entries} integer column counts.")


if __name__ == "__main__":
    _self_test()
