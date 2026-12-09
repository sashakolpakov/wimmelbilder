"""Enumerate positive square residues with floor(s²/N) = u v² in a short window.

square_window_lifts(N, U) yields compressed families for squarefree 1 <= u <= U.
Each family represents (s, v, t) = (c s0, c v0, c² t0), 1 <= c <= max_multiplier,
where 0 < s < N and 1 <= t = s² - u N v² <= 2 ceil(sqrt(N)) is a principal
residue mod N. The quotient-zero case is excluded. Run this file to check the
enumeration against direct integer searches.

With centered_width=W, the same functions yield families with 0 < |t| <= W
and use the nearest quotient instead. This mode requires 2W < N and a
nonsquare radicand uN for every kernel processed.
"""

from collections.abc import Iterator
from dataclasses import dataclass
from math import gcd, isqrt


@dataclass(frozen=True)
class LiftFamily:
    u: int
    s0: int
    v0: int
    t0: int
    max_multiplier: int


def _sqrt_convergents(radicand: int) -> Iterator[tuple[int, int]]:
    """Convergents of a positive nonsquare integer's square root."""
    root = isqrt(radicand)
    offset, denominator, quotient = 0, 1, root
    old_num, num = 0, 1
    old_den, den = 1, 0
    while True:
        old_num, num = num, quotient * num + old_num
        old_den, den = den, quotient * den + old_den
        yield num, den
        offset = denominator * quotient - offset
        denominator = (radicand - offset * offset) // denominator
        quotient = (root + offset) // denominator


def _strip_pairs(
    radicand: int, start: int, stop: int, num: int, den: int,
    centered_radius: int | None = None,
) -> Iterator[tuple[int, int]]:
    """Candidates for start <= v <= stop < 2 start, using a convergent num/den."""
    if start <= den <= stop:
        # On the line den*s - num*v = 0 only the convergent is primitive.
        yield num, den

    scale = 8 * start * start
    root_floor = isqrt(radicand * scale * scale)
    if centered_radius is None:
        # The positive short window fits between the root and root + 2/start².
        lower_slope, upper_slope = root_floor, root_floor + 17
        max_determinant = 3
    else:
        # |s/v - root| <= centered_radius/v². The convergent has den <= start
        # and its successor has denominator > start, so |den*s-num*v| < H+2.
        lower_slope = root_floor - 8 * centered_radius
        upper_slope = root_floor + 8 * centered_radius + 1
        max_determinant = centered_radius + 1
    inverse = pow(num, -1, den) if den > 1 else 0
    for determinant in range(-max_determinant, max_determinant + 1):
        if determinant == 0:
            continue
        lower_v, upper_v = start, stop
        intercept = determinant * scale
        # Substitute den*s = num*v + determinant into the two strip bounds.
        inequalities = (
            (den * lower_slope - num * scale, intercept),
            (num * scale - den * upper_slope, -intercept),
        )
        for coefficient, bound in inequalities:
            # coefficient * v <= bound
            if coefficient > 0:
                upper_v = min(upper_v, bound // coefficient)
            elif coefficient < 0:
                lower_v = max(lower_v, -((-bound) // coefficient))
            elif bound < 0:
                upper_v = lower_v - 1
                break
        # The numerator is integral exactly on this arithmetic progression.
        # For a nonzero determinant the ratios are distinct; their spacing is
        # at least 1/(4*start²), so even a large partial quotient is harmless.
        first_v = lower_v + (-determinant * inverse - lower_v) % den
        for v in range(first_v, upper_v + 1, den):
            yield (num * v + determinant) // den, v


def primitive_lifts(
    modulus: int, u: int, *, centered_width: int | None = None
) -> Iterator[LiftFamily]:
    """Yield primitive families for one u. A centered width W selects 0 < |t| <= W."""
    if modulus < 2 or u < 1:
        raise ValueError("modulus must be at least 2 and u must be positive")
    if centered_width is not None and not 0 <= 2 * centered_width < modulus:
        raise ValueError("centered width must be nonnegative and less than half the modulus")
    if u >= modulus:
        return
    radicand = modulus * u
    root = isqrt(radicand)
    if centered_width is None:
        aperture = min(modulus - 1, 2 * (isqrt(modulus - 1) + 1))
        if root * root == radicand:
            # The first square above (root*v)² already exceeds this window.
            return
        min_residual = 1
        centered_radius = None
    else:
        if root * root == radicand:
            raise ValueError("the centered strip requires a nonsquare radicand")
        aperture = centered_width
        min_residual = -aperture
        centered_radius = (aperture + root - 1) // root
    max_v = isqrt(((modulus - 1) ** 2 - min_residual) // radicand)
    convergents = _sqrt_convergents(radicand)
    num, den = next(convergents)
    next_num, next_den = next(convergents)
    start = 1
    while start <= max_v:
        while next_den <= start:
            num, den = next_num, next_den
            next_num, next_den = next(convergents)
        stop = min(2 * start - 1, max_v)
        for s, v in _strip_pairs(radicand, start, stop, num, den, centered_radius):
            t = s * s - radicand * v * v
            if (0 < s < modulus and t != 0 and min_residual <= t <= aperture
                    and gcd(s, v) == 1):
                count = min((modulus - 1) // s, isqrt(aperture // abs(t)))
                yield LiftFamily(u, s, v, t, count)
        start *= 2


def square_window_lifts(
    modulus: int, max_kernel: int, *, centered_width: int | None = None
) -> Iterator[LiftFamily]:
    """Yield each squarefree-u family once, passing the window to primitive_lifts."""
    if modulus < 2 or max_kernel < 0:
        raise ValueError("modulus must be at least 2 and max_kernel nonnegative")
    if centered_width is not None and not 0 <= 2 * centered_width < modulus:
        raise ValueError("centered width must be nonnegative and less than half the modulus")
    limit = min(max_kernel, modulus - 1)
    squarefree = bytearray([1]) * (limit + 1)
    for root in range(2, isqrt(limit) + 1):
        square = root * root
        for multiple in range(square, limit + 1, square):
            squarefree[multiple] = 0
    for u in range(1, limit + 1):
        if squarefree[u]:
            yield from primitive_lifts(modulus, u, centered_width=centered_width)


def _self_test() -> None:
    checked_kernels = checked_roots = checked_banks = 0
    for modulus in range(2, 201):
        limit = min(24, modulus - 1)
        aperture = 2 * (isqrt(modulus - 1) + 1)
        bank_expected = []
        for u in range(1, limit + 1):
            expected = []
            for s in range(1, modulus):
                quotient, t = divmod(s * s, modulus)
                v = isqrt(quotient // u)
                if v and u * v * v == quotient and 1 <= t <= aperture:
                    expected.append((s, v, t))
            families = list(primitive_lifts(modulus, u))
            actual = sorted(
                (c * f.s0, c * f.v0, c * c * f.t0)
                for f in families
                for c in range(1, f.max_multiplier + 1)
            )
            assert actual == expected, (modulus, u, actual, expected)
            assert all(gcd(f.s0, f.v0) == 1 and f.u == u for f in families)
            if all(u % (i * i) for i in range(2, isqrt(u) + 1)):
                bank_expected.extend(families)
            checked_kernels += 1
            checked_roots += len(expected)
        assert list(square_window_lifts(modulus, limit)) == bank_expected
        checked_banks += 1
    m = 1 << 130
    assert list(primitive_lifts(m * m - 1, 1)) == [LiftFamily(1, m, 1, 1, isqrt(2 * m))]
    assert list(primitive_lifts(m * m + 1, 1)) == [LiftFamily(1, m + 1, 1, 2 * m, 1)]
    assert not list(primitive_lifts(m * m, 1))
    assert not list(square_window_lifts(7, 0))
    print(f"Verified {checked_kernels} fixed kernels, {checked_roots} expanded roots, "
          f"{checked_banks} squarefree banks, three large radicands, and the empty bank.")


if __name__ == "__main__":
    _self_test()
