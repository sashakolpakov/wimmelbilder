"""Certified dyadic projections of the odd-numerator square chart, for L <= d.

Uses python-flint complex balls. Coordinates on the padded ring have N*d²
ticks per turn. Runtime depends on the number of square sheets and the order
of the uniform sum, independently of the number of shifts within one sheet.
"""

from math import comb, isqrt

from flint import acb, arb, ctx, fmpq

from dyadic_square_slice import ceil_div, square_progressions


def _weighted_geometric(first, step, length, side, order, coefficients,
                        frequency, period, root):
    """Sum c((v-1)/2)*exp(2πi*frequency*i/period) on one bucket and AP."""
    degree = order - 1
    bucket = ((first - 1) // 2) // side
    values = []
    for i in range(min(length, order)):
        w = (first + step * i - 1) // 2
        values.append(sum(coefficients[j] * comb(w - j * side + degree, degree)
                          for j in range(bucket + 1)))
    differences = []
    while values:
        differences.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]

    if frequency % period == 0:
        return sum(x * comb(length, k + 1) for k, x in enumerate(differences))
    z = root(frequency)
    end = root(length * frequency)
    divisor = 1 - z
    moment = (1 - end) / divisor
    result = differences[0] * moment
    for k, coefficient in enumerate(differences[1:], 1):
        # M_k = sum_{i<n} binom(i,k) z^i. Subtract z M_k to telescope.
        moment = (z * moment - comb(length, k) * end) / divisor
        result += coefficient * moment
    return result


def _arm_score(n, tick, width, period, level, m, side, order, arm, root):
    block = period // level
    high = 1 + 2 * order * (side - 1)
    shift_phase = -m * arm * pow(n, -1, period)
    coefficients = [(-1)**j * comb(order, j) for j in range((high - 1) // (2 * side) + 1)]
    sheet_lo = ceil_div(tick - max(arm, arm * high**2), n)
    sheet_hi = (tick + period * width - 1 - min(arm, arm * high**2)) // n
    total = acb(0)
    for k in range(sheet_lo, sheet_hi + 1):
        low_square, high_square = tick - k * n, tick + period * width - 1 - k * n
        if arm == -1:
            low_square, high_square = -high_square, -low_square
        low_square = max(low_square, 1)
        high_square = min(high_square, high**2)
        if low_square > high_square:
            continue
        lo, hi = isqrt(low_square - 1) + 1, isqrt(high_square)
        # Retain the full modulus as the step even when square roots coalesce.
        if block == 1:
            runs = [(1, 2)]
        elif k % 2:
            runs = square_progressions(-arm * k * n, block.bit_length() - 1)
        else:
            continue
        for residue, step in runs:
            first = lo + (residue - lo) % step
            if first > hi:
                continue
            assert shift_phase * step**2 % period == 0
            for b in range((first - 1) // (2 * side), (hi - 1) // (2 * side) + 1):
                lower = max(first, 1 + 2 * side * b)
                upper = min(hi, 2 * side * (b + 1) - 1)
                v = lower + (first - lower) % step
                if v <= upper:
                    count = (upper - v) // step + 1
                    total += root(shift_phase * v*v - m*k) * _weighted_geometric(
                        v, step, count, side, order, coefficients,
                        2 * shift_phase * v * step, period, root)
    return total * n / (level * side**order)


def geometric_projection(modulus, tick, width, dilation, level, frequency, side,
                         repetitions, *, multiplier=1, bits=80):
    """Return an acb enclosure of the named projection of radius <= 2**(-bits).

    D=dilation², G(t)=F(ceil(t/D)), and the positive phase convention is
    (1/L) sum_j exp(2πi*frequency*j/L) G(tick+j*N*D/L). Odd numerators are
    1+2*sum of repetitions uniforms on range(side). Choose multiplier +1 or
    -1 for a single arm, or None for the equal mixture. The geometric levels
    supported here are powers of two L <= dilation. For the usual chart
    D*width <= N and side = O(sqrt(N)), at most O(1+repetitions²) sheets
    occur per arm. Other widths/sides pay for their actual sheet counts.
    """
    if modulus < 3 or modulus % 2 == 0 or not 1 <= width <= modulus:
        raise ValueError("expected odd modulus >= 3 and width in [1, modulus]")
    if dilation < 1 or dilation & (dilation - 1):
        raise ValueError("dilation must be a positive power of two")
    if level < 1 or level & (level - 1) or level > dilation:
        raise ValueError("geometric level must be a positive power of two <= dilation")
    if side < 1 or repetitions < 1 or 1 + 2 * repetitions * (side - 1) >= modulus:
        raise ValueError("expected positive side/order and largest odd numerator < modulus")
    if multiplier not in (1, -1, None) or bits < 0:
        raise ValueError("expected multiplier 1, -1, or None and nonnegative precision bits")
    period = dilation**2
    tick %= modulus * period
    m = frequency % level
    arms = (1, -1) if multiplier is None else (multiplier,)
    precision = bits + 40 + 2 * repetitions * (modulus.bit_length() + period.bit_length())
    while True:
        with ctx.workprec(precision):
            def root(angle):
                return acb(fmpq(2 * (angle % period), period)).exp_pi_i()

            score = sum((_arm_score(modulus, tick, width, period, level, m, side,
                                    repetitions, a, root) for a in arms), acb(0)) / len(arms)
            if score.rad().upper() <= arb(2)**(-bits):
                return score
        precision *= 2
