"""Draw k in 1..N-1 with weight proportional to the product of csc²(π a_i k/N).

The modulus N must be odd and the slopes a_i must be units. The list of
slopes determines the lattice dimension. Use --find-factor for deterministic
collision searches through the same coefficient boxes. Requires python-flint.
"""

import argparse
from bisect import bisect_right
from itertools import groupby, product
from math import gcd, isqrt, lcm, prod
from random import SystemRandom

from flint import arb, ctx, fmpz_mat, fmpz_mod_poly_ctx


def dyadic_levels(limit):
    """Return (centered-box width, integer weight) pairs for one coordinate."""
    last = 1 << (limit.bit_length() - 1)
    levels = []
    for exponent in range(limit.bit_length()):
        start = 1 << exponent
        height = (last // start) ** 2
        next_height = height // 4
        levels.append((min(2 * start - 1, limit), height - next_height))
    return levels


class CenteredBox:
    """A reduced row basis and a coefficient envelope for one centered box."""

    def __init__(self, widths, lattice_basis):
        self.widths = widths
        dimension = len(widths)
        scale = lcm(*widths)
        factors = [scale // width for width in widths]
        scaled = fmpz_mat([[entry * factor for entry, factor in zip(row, factors)]
                           for row in lattice_basis])
        reduced = scaled.lll(gram="exact")
        self.rows = tuple(tuple(int(reduced[i, j]) // factors[j] for j in range(dimension))
                          for i in range(dimension))
        inverse = reduced.inv()
        # In scaled coordinates each entry has magnitude at most scale.
        self.bounds = tuple(int((scale * sum(abs(inverse[i, j]) for i in range(dimension))).floor())
                            for j in range(dimension))
        self.count = prod(2 * bound + 1 for bound in self.bounds) - 1

    def contains(self, point):
        return all(abs(entry) <= width for entry, width in zip(point, self.widths))

    def point(self, ordinal):
        """Decode one of count nonzero coefficient tuples. Return None outside the box."""
        # Every radix is odd; the all-zero coefficient tuple is the middle ordinal.
        if ordinal >= self.count // 2:
            ordinal += 1
        point = [0] * len(self.widths)
        for bound, row in zip(self.bounds, self.rows):
            ordinal, digit = divmod(ordinal, 2 * bound + 1)
            coefficient = digit - bound
            for j, entry in enumerate(row):
                point[j] += coefficient * entry
        return point if self.contains(point) else None

    def has_nonzero_point(self):
        if any(self.contains(row) for row in self.rows):
            return True
        # With no row witness the first reduced row has scaled norm > scale.
        # LLL then bounds the number of candidate digits in terms of dimension.
        return any(self.point(i) is not None for i in range(self.count))

    def meeting_residues(self, modulus, inverse_first):
        """Build left and negative-right residues whose differences cover all digits."""
        size = self.count + 1
        target = isqrt(size - 1) + 1
        steps = [row[0] * inverse_first % modulus for row in self.rows]
        # Start each coordinate at its negative bound, then use unsigned digits.
        offset = -sum(bound * step for bound, step in zip(self.bounds, steps))
        left = [offset % modulus]
        negative_right = [0]
        splitting_left = True
        for bound, step in zip(self.bounds, steps):
            radix = 2 * bound + 1
            low = min(radix, target // len(left)) if splitting_left else 1
            if low < radix:
                splitting_left = False
            # Splitting one crossing radix may pad its final digit block. A
            # collision in that padding still gives a directly verified gcd.
            high = (radix + low - 1) // low
            if low > 1:
                left = [(value + i * step) % modulus for value in left for i in range(low)]
            if high > 1:
                negative_right = [(value - i * low * step) % modulus
                                  for value in negative_right for i in range(high)]
        return left, negative_right


def collision_factor(modulus, residues, ring):
    """Find a proper gcd among differences using a monic product over distinct residues."""
    ordered = sorted(value % modulus for value in residues)
    points = [point for point, _ in groupby(ordered)]
    if len(points) < 2:
        return None
    variable = ring.gen()
    layer = [variable - point for point in points]
    while len(layer) > 1:
        parents = [layer[i] * layer[i + 1] for i in range(0, len(layer) - 1, 2)]
        if len(layer) % 2:
            parents.append(layer[-1])
        layer = parents
    # The derivative at x is the product of its differences from every other point.
    values = layer[0].derivative().multipoint_evaluate(points)
    for point, value in zip(points, values):
        divisor = gcd(int(value), modulus)
        if 1 < divisor < modulus:
            return divisor
        if divisor == modulus:
            for other in points:
                candidate = gcd(point - other, modulus)
                if 1 < candidate < modulus:
                    return candidate
            raise ArithmeticError("A nonunit derivative had no nonunit difference.")
    return None


def accept_coordinate(rng, modulus, magnitude):
    """Exact coin of bias 4 start²/(N sin(π magnitude/N))², start the dyadic floor."""
    start = 1 << (magnitude.bit_length() - 1)
    bits = prefix = 0
    while True:
        prefix = (prefix << 32) | rng.getrandbits(32)
        bits += 32
        with ctx.workprec(bits + 2 * modulus.bit_length() + 32):
            sine = (arb(magnitude) / modulus).sin_pi()
            ratio = arb(4 * start**2) / (modulus * sine) ** 2
            if arb(prefix + 1) / (1 << bits) < ratio:
                return True
            if arb(prefix) / (1 << bits) > ratio:
                return False


class JointInversionSampler:
    """Prepare the integer envelope once, then draw independent frequencies."""

    def __init__(self, modulus, slopes):
        slopes = tuple(slopes)
        if modulus < 3 or modulus % 2 == 0:
            raise ValueError("The modulus must be odd and at least 3.")
        if not slopes or any(gcd(slope, modulus) != 1 for slope in slopes):
            raise ValueError("Supply at least one slope, each coprime to the modulus.")
        self.modulus = modulus
        self.inverse_first = pow(slopes[0], -1, modulus)
        dimension = len(slopes)
        first_row = [slope * self.inverse_first % modulus for slope in slopes]
        basis = [first_row]
        for i in range(1, dimension):
            row = [0] * dimension
            row[i] = modulus
            basis.append(row)

        self.boxes = []
        self.cumulative = []
        mass = 0
        levels = dyadic_levels(modulus // 2)
        for choices in product(levels, repeat=dimension):
            box = CenteredBox(tuple(width for width, _ in choices), basis)
            if box.has_nonzero_point():
                mass += box.count * prod(weight for _, weight in choices)
                self.boxes.append(box)
                self.cumulative.append(mass)

    def draw(self, rng):
        while True:
            i = bisect_right(self.cumulative, rng.randrange(self.cumulative[-1]))
            box = self.boxes[i]
            point = box.point(rng.randrange(box.count))
            if point is None:
                continue
            # Summing the nested box weights telescopes coordinatewise to a
            # multiple of 1/start². The sine coins cancel those dyadic factors.
            if all(accept_coordinate(rng, self.modulus, abs(entry)) for entry in point):
                return point[0] * self.inverse_first % self.modulus

    def find_factor(self):
        """Return the first verified proper divisor, or None after all boxes."""
        ring = fmpz_mod_poly_ctx(self.modulus)
        for box in sorted(self.boxes, key=lambda item: item.count):
            left, negative_right = box.meeting_residues(self.modulus, self.inverse_first)
            factor = collision_factor(self.modulus, left + negative_right, ring)
            if factor is not None:
                return factor
        return None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modulus", type=int)
    parser.add_argument("slopes", type=int, nargs="+")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--draws", type=int, default=1)
    mode.add_argument("--find-factor", action="store_true")
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("--draws must be positive")
    try:
        sampler = JointInversionSampler(args.modulus, args.slopes)
    except ValueError as error:
        parser.error(str(error))
    if args.find_factor:
        factor = sampler.find_factor()
        print(factor if factor is not None else "no factor found")
    else:
        random_bits = SystemRandom()
        for _ in range(args.draws):
            print(sampler.draw(random_bits))
