"""Draw four-tap Jacobi power frequencies for an odd squarefree semiprime.

Example: python3 four-hidden-modulations-sampler.py 35 1 1 0 1 0 --draws 5
Give C00 C01 C10 C11 in row order. Each entry is RE or RE,IM in rational
notation. For example, 2/3,-1/7 denotes 2/3-i/7. Put options before `--`
when positional fractions start with a minus sign. Requires python-flint.
"""

import argparse
from fractions import Fraction
from math import gcd, lcm
from operator import index
from random import SystemRandom
from typing import NamedTuple

from flint import fmpz


def jacobi(value, modulus):
    return int(fmpz(value).jacobi(modulus))


def gaussian_parts(value):
    """Return exact real and imaginary parts. Pairs of Fractions preserve rational input."""
    if isinstance(value, complex):
        return Fraction(value.real), Fraction(value.imag)
    if isinstance(value, (tuple, list)):
        real, imag = value
        return Fraction(real), Fraction(imag)
    return Fraction(value), Fraction(0)


class FourTapWeights:
    def __init__(self, matrix):
        rows = tuple(tuple(row) for row in matrix)
        if len(rows) != 2 or any(len(row) != 2 for row in rows):
            raise ValueError("Supply a 2-by-2 coefficient matrix.")
        parts = [gaussian_parts(z) for row in rows for z in row]
        scale = lcm(*(x.denominator for z in parts for x in z))
        taps = [(int(a * scale), int(b * scale)) for a, b in parts]
        self.weights = {}
        for parity in (-1, 1):
            for ratio in (-1, 1):
                signs = (1, parity * ratio, ratio, parity)
                real = sum(z[0] * s for z, s in zip(taps, signs))
                imag = sum(z[1] * s for z, s in zip(taps, signs))
                self.weights[parity, ratio] = real * real + imag * imag
        self.maximum = max(self.weights.values())
        if self.maximum == 0:
            raise ValueError("At least one coefficient must be nonzero.")
        # At k=0 only C11 survives; at k=-h only C00 survives. A bilinear
        # form's squared magnitude on the two real cubes is largest at vertices,
        # so the same maximum bounds endpoint and nonunit weights.
        self.at_zero = sum(x * x for x in taps[3])
        self.at_negative_gap = sum(x * x for x in taps[0])
        self.favorable = all(self.weights[d, 1] >= self.weights[d, -1] for d in (-1, 1))


class Outcome(NamedTuple):
    status: str
    value: int | None = None


class _ProperFactor(Exception):
    pass


class FourModulationSampler:
    """Reuse the same named prime and optional hidden setup across gaps and matrices."""

    def __init__(self, modulus, rng=None):
        self.modulus = index(modulus)
        if self.modulus < 3 or self.modulus % 2 == 0:
            raise ValueError("The modulus must be odd and at least 3.")
        self.rng = SystemRandom() if rng is None else rng
        self.naming_unit = None
        self.helper = None

    def _is_unit(self, value):
        divisor = gcd(value, self.modulus)
        if 1 < divisor < self.modulus:
            raise _ProperFactor(divisor)
        return divisor == 1

    def _choose_jacobi(self, sign, limit):
        for _ in range(limit):
            value = self.rng.randrange(1, self.modulus)
            if self._is_unit(value) and jacobi(value, self.modulus) == sign:
                return value
        return None

    def _raw_proposal(self, gap, weights):
        n = self.modulus
        k = self.rng.randrange(n)
        self._is_unit(k)
        self._is_unit(k + gap)
        if k == 0:
            return k, weights.at_zero
        if k == n - gap:
            return k, weights.at_negative_gap
        if weights.favorable:
            parity = jacobi(k * (k + gap), n)
            return k, weights.weights[parity, -1]
        return None

    def _mobius_proposal(self, gap, weights):
        n = self.modulus
        if not self._is_unit(self.rng.randrange(n)):
            return None
        v = self.rng.randrange(1, n)
        self._is_unit(v)  # Every nonunit in this interval gives a proper factor.
        x = v * v % n
        if self.rng.getrandbits(1):
            x = x * self.naming_unit % n
        ratio = 1
        if not weights.favorable and self.rng.getrandbits(1):
            x = x * self.helper % n
            ratio = -1
        if not self._is_unit(x - 1):
            return None
        k = gap * pow(x - 1, -1, n) % n
        parity = jacobi(x, n)
        weight = weights.weights[parity, ratio]
        if weights.favorable:
            weight -= weights.weights[parity, -1]
        return k, weight

    def draw(self, gap, matrix, *, max_proposals=128, setup_limit=128):
        """Return a factor, frequency, setup-conditional frequency, or explicit timeout.

        The conditional-frequency law requires the positive-Jacobi helper to
        be a nonsquare at both primes, a probability-1/2 setup event. A proper
        factor can supersede either sampler's ideal output. A fresh instance
        starts a new setup. Each missing setup unit gets at most setup_limit
        candidates; the frequency search uses at most max_proposals trials.
        """
        gap = index(gap) % self.modulus
        if gap == 0:
            raise ValueError("The gap must be a unit modulo N.")
        max_proposals, setup_limit = index(max_proposals), index(setup_limit)
        if max_proposals < 0 or setup_limit < 0:
            raise ValueError("Sampling limits must be nonnegative.")
        weights = matrix if isinstance(matrix, FourTapWeights) else FourTapWeights(matrix)
        try:
            self._is_unit(gap)
            if max_proposals == 0:
                return Outcome("proposal-timeout")
            if self.naming_unit is None:
                self.naming_unit = self._choose_jacobi(-1, setup_limit)
                if self.naming_unit is None:
                    return Outcome("setup-timeout")
            if not weights.favorable and self.helper is None:
                self.helper = self._choose_jacobi(1, setup_limit)
                if self.helper is None:
                    return Outcome("setup-timeout")
            # Favorable mode proposes the baseline from a raw residue (2/3)
            # and the nonnegative excess from H (1/3). The other mode uses
            # equal weights for raw nonadmitted and uniform labelled units.
            modes = 3 if weights.favorable else 2
            for _ in range(max_proposals):
                if self.rng.randrange(modes) == 0:
                    proposal = self._mobius_proposal(gap, weights)
                else:
                    proposal = self._raw_proposal(gap, weights)
                if proposal is not None:
                    k, weight = proposal
                    if self.rng.randrange(weights.maximum) < weight:
                        return Outcome("frequency" if weights.favorable else "conditional-frequency", k)
            return Outcome("proposal-timeout")
        except _ProperFactor as discovery:
            return Outcome("factor", discovery.args[0])


def parse_coefficient(text):
    try:
        parts = text.split(",")
        if len(parts) == 1:
            return Fraction(parts[0])
        if len(parts) == 2:
            return Fraction(parts[0]), Fraction(parts[1])
    except (ValueError, ZeroDivisionError):
        pass
    raise argparse.ArgumentTypeError("expected RE or RE,IM with rational components")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modulus", type=int)
    parser.add_argument("gap", type=int)
    parser.add_argument("coefficients", type=parse_coefficient, nargs=4, metavar="C")
    parser.add_argument("--draws", type=int, default=1)
    parser.add_argument("--max-proposals", type=int, default=128)
    parser.add_argument("--setup-limit", type=int, default=128)
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("--draws must be positive")
    try:
        sampler = FourModulationSampler(args.modulus)
        weights = FourTapWeights((args.coefficients[:2], args.coefficients[2:]))
        for _ in range(args.draws):
            result = sampler.draw(args.gap, weights, max_proposals=args.max_proposals,
                                  setup_limit=args.setup_limit)
            print(result.status, *(() if result.value is None else (result.value,)))
            if result.status == "factor":
                break
    except ValueError as error:
        parser.error(str(error))
