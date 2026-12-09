"""Sample the power spectrum of a centered affine inversion count using python-flint."""

import argparse
from bisect import bisect_right
from collections import Counter
from math import gcd
from random import SystemRandom

from flint import arb, ctx


def floor_sum(length, modulus, slope, intercept):
    """Sum floor((slope*i + intercept)/modulus) for 0 <= i < length."""
    total = 0
    while True:
        quotient, slope = divmod(slope, modulus)
        total += quotient * length * (length - 1) // 2
        quotient, intercept = divmod(intercept, modulus)
        total += quotient * length
        top = slope * length + intercept
        if top < modulus:
            return total
        length, intercept = divmod(top, modulus)
        slope, modulus = modulus, slope


def hits(modulus, slope, first, last, low, high):
    """Count k in [first,last] whose image slope*k mod modulus is in [low,high]."""
    length = last - first + 1
    start = slope * first
    return (floor_sum(length, modulus, slope, start - low)
            - floor_sum(length, modulus, slope, start - high - 1))


def magnitudes(modulus):
    limit = modulus // 2
    for bit in range(limit.bit_length()):
        low = 1 << bit
        yield low, min(2 * low - 1, limit)


def accept_point(rng, modulus, k, residue, j_scale, r_scale):
    """Compare an unbiased random binary fraction with the certified sine ratio."""
    bits = 0
    prefix = 0
    while True:
        prefix = (prefix << 32) | rng.getrandbits(32)
        bits += 32
        with ctx.workprec(bits + 2 * modulus.bit_length() + 32):
            first = (arb(k) / modulus).sin_pi()
            second = (arb(min(residue, modulus - residue)) / modulus).sin_pi()
            ratio = (arb(16 * (j_scale * r_scale) ** 2)
                     / (modulus**4 * (first * second) ** 2))
            if arb(prefix + 1) / (1 << bits) < ratio:
                return True
            if arb(prefix) / (1 << bits) > ratio:
                return False


class InversionSampler:
    def __init__(self, modulus, slope):
        if modulus < 3 or modulus % 2 == 0 or gcd(modulus, slope) != 1:
            raise ValueError("An odd modulus and a unit slope are required.")
        self.modulus = modulus
        self.slope = slope % modulus
        self.cells = []
        self.cumulative = []
        mass = 0
        scale = 1 << (4 * modulus.bit_length())
        for first, last in magnitudes(modulus):
            for r_scale, end in magnitudes(modulus):
                for low, high in ((r_scale, end), (modulus - end, modulus - r_scale)):
                    count = hits(modulus, self.slope, first, last, low, high)
                    if count:
                        mass += count * (scale // (first * r_scale) ** 2)
                        self.cells.append((first, last, low, high, r_scale, count))
                        self.cumulative.append(mass)

    def draw(self, rng):
        modulus, slope = self.modulus, self.slope
        while True:
            cell = bisect_right(self.cumulative, rng.randrange(self.cumulative[-1]))
            first, last, low, high, r_scale, count = self.cells[cell]
            rank = rng.randrange(count)
            left, right = first, last
            while left < right:
                mid = (left + right) // 2
                if hits(modulus, slope, first, mid, low, high) > rank:
                    right = mid
                else:
                    left = mid + 1
            residue = slope * left % modulus
            if accept_point(rng, modulus, left, residue, first, r_scale):
                return left if rng.getrandbits(1) else modulus - left


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modulus", type=int)
    parser.add_argument("slope", type=int)
    parser.add_argument("draws", type=int)
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("draws must be positive")
    sampler = InversionSampler(args.modulus, args.slope)
    random_bits = SystemRandom()
    counts = Counter(gcd(sampler.draw(random_bits), args.modulus) for _ in range(args.draws))
    print(dict(sorted(counts.items())))
