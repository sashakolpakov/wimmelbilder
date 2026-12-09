"""Finite algebra check for all-input-count-comparison-on-small-grids.md.

All modular root records are enumerated directly. Known test primes are used
for the independent divisor-layer tables and to select the favorable width and
sector. Costs of enumeration here are not the costs postulated in the theorem.
"""

from math import gcd, isqrt, prod
from random import Random

import numpy as np
from flint import fmpz

from verify_fractional_window_counts import (
    decode, forward_box, grid_primes, square_preimages, triangle,
)


def divisors(primes):
    values = {1}
    for p in primes:
        values.update([p * v for v in values])
    return sorted(values)


def fingerprint(units, denominator):
    return sum(
        (int(fmpz(u).jacobi(denominator) < 0) << i) for i, u in enumerate(units)
    )


def walsh_sum(arms):
    """Unnormalized Walsh sums at each start. Keep all arithmetic integral."""
    result = np.array(arms, dtype=np.int64)
    step = 1
    while step < len(result):
        for first in range(0, len(result), 2 * step):
            left = result[first:first + step]
            right = result[first + step:first + 2 * step]
            old_left = left.copy()
            left[:] = old_left + right
            right[:] = old_left - right
        step *= 2
    return result


def exact_layers(divisor_list):
    # The conditional average on x mod m of R_N(x) is exactly R_m(x).
    layers = {}
    for m in divisor_list:
        values = np.array(square_preimages(m), dtype=np.int64)
        for d, previous in layers.items():
            if m % d == 0:
                values -= np.tile(previous, m // d)
        layers[m] = values
    return layers


def decode_bits(modulus, width, counts, phase_index, count_denominator, start_shift=0):
    """Select a coordinate with a guessed phase in units of 1/256 turn."""
    residue = 1
    smallest = None
    for a in range(2, modulus.bit_length() + 1):
        period = 1 << a
        grid = max(period, 256)
        phase = (residue * (grid // period) + phase_index * (grid // 256)) % grid
        quadrant = ((4 * phase + grid // 2) // grid) % 4
        start = start_shift + modulus // period + (width // 2 if quadrant % 2 else 0)
        value = counts[start % len(counts)]
        predicted_positive = quadrant in (0, 3)
        if (value > 0) != predicted_positive:
            residue += period // 2
        magnitude = abs(value)
        if smallest is None or magnitude < smallest:
            smallest = magnitude
    # Squaring gives an exact test of margin > 0.1 B^(3/2).
    assert 100 * smallest**2 > width**3 * count_denominator**2
    return residue


def check_case(primes, seed):
    modulus = prod(primes)
    target = modulus // min(primes)
    width = target // 2
    n = modulus.bit_length()
    length = (4 * (n + 1) - 1).bit_length()
    rng = Random(seed)
    units = []
    while len(units) < length:
        u = rng.randrange(1, modulus)
        if gcd(u, modulus) == 1:
            units.append(u)
    sector = fingerprint(units, target)
    competitors = {modulus} | {modulus // p for p in primes if p != min(primes)}
    assert all(fingerprint(units, m) != sector for m in competitors)

    root_counts = np.array(square_preimages(modulus), dtype=np.int64)
    xs = np.arange(modulus, dtype=np.int64)
    products = [1]
    for u in units:
        products.extend([v * u % modulus for v in products])
    arms = [root_counts[(xs * pow(u, -1, modulus)) % modulus] for u in products]
    actual = walsh_sum(arms)

    expected = np.zeros_like(actual)
    layers = exact_layers(divisors(primes))
    for m, layer in layers.items():
        expected[fingerprint(units, m)] += np.tile(layer, modulus // m)
    assert np.array_equal(actual, len(products) * expected)

    values = (actual[sector] - (len(products) if sector == 0 else 0)).tolist()
    counts = triangle(values, width)
    grids = list(grid_primes(modulus, 257))
    profiles = []
    for s in grids:
        inverse = pow(s, -1, modulus)
        profiles.append((s, [1 if counts[t * inverse % modulus] >= 0 else -1
                             for t in range(s)]))
    factor, square, _ = decode(modulus, profiles)
    assert (factor, square) == (target, target**2)
    phase_index = 0 if target % 4 == 1 else -64
    recovered = decode_bits(modulus, width, counts, phase_index, len(products))
    assert recovered == modulus // target

    # Sum exactly over all discrete midpoint thresholds by the clipping identity.
    # Each row being clipped here is an ordinary, single-dilation box count.
    clip_limit = 1000 * (n + 1)**2 * (isqrt(width - 1) + 1)
    combined = np.zeros(modulus, dtype=np.int64)
    for e, arm in enumerate(arms):
        deviations = np.array(forward_box(arm.tolist(), width)) - width
        assert sum(int(s)**2 for s in deviations) <= modulus * (n + 2) * width
        sign = (-1)**((sector & e).bit_count())
        combined += sign * np.clip(deviations, -clip_limit, clip_limit)
    backward_boxes = np.roll(forward_box(combined.tolist(), width), width - 1).tolist()
    shift = modulus // 7
    rounded_phase = phase_index + (512 * shift + target) // (2 * target)
    recovered_from_boxes = decode_bits(modulus, width, backward_boxes, rounded_phase,
                                       len(products), start_shift=shift)
    assert recovered_from_boxes == recovered
    print(f"N={modulus}, C={target}, sector={sector}, arms={len(products)}, "
          f"exact sector/start checks={actual.size}, certified CRT square={square}, "
          f"dyadic and single-box cofactor={recovered}")


if __name__ == "__main__":
    for factors in [(17, 23), (17, 17, 23), (17, 23, 23), (13, 17, 19), (23, 23, 23)]:
        check_case(factors, 87)
