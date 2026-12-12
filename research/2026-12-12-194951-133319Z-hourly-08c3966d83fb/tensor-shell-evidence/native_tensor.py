"""Bare-n exact tensor reports with reference trial search and field enumeration."""

from collections import Counter
from math import gcd, isqrt
from random import SystemRandom

from tensor_masks import sample_connected


def parity_basis(rows):
    basis, combinations, pivots = [], [], {}
    for initial in rows:
        row, combination = initial, 0
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = len(basis)
                basis.append(row)
                combination ^= 1 << pivots[pivot]
                break
            j = pivots[pivot]
            combination ^= 1 << j
            row ^= basis[j]
        combinations.append(combination)
    return basis, combinations


def encode(mask, rows):
    return sum(((mask & row).bit_count() % 2) << i for i, row in enumerate(rows))


def native_weights(prime, shifts, basis):
    squares = {(j * j) % prime for j in range(1, prime)}
    answer = [0] * (1 << len(basis))
    for x in range(prime):
        negative, zero = 0, 0
        for i, shift in enumerate(shifts):
            value = (x - shift) % prime
            if value == 0:
                zero |= 1 << i
            elif value not in squares:
                negative |= 1 << i
        assert zero.bit_count() <= 1
        answer[encode(negative, basis)] += 1
        answer[encode(negative | zero, basis)] += 1
    return answer


class NativeParities:
    def __init__(self, n, shifts):
        self.n, self.shifts = n, tuple(shifts)
        if n < 9 or not n % 2 or not shifts:
            raise ValueError("an odd composite and nonempty shift list are required")
        for i, a in enumerate(shifts):
            for b in shifts[:i]:
                g = gcd(a - b, n)
                if g != 1:
                    raise ValueError("non-unit shift difference", g)
        self.max_band = isqrt(n).bit_length() - 1
        self.ticket_size = 1 << (self.max_band // 2)

    def branch(self, basis, ticket):
        rank = len(basis)
        size = 1 << rank
        if not 1 <= ticket <= self.ticket_size:
            raise ValueError("ticket outside gate grid")
        if not rank:
            return [1], "constant", 0
        envelope = len(self.shifts) * size
        band = self.max_band
        while ticket * (1 << (band // 2)) > envelope * self.ticket_size:
            band -= 1
        limit = min((1 << (band + 1)) - 1, isqrt(self.n))
        prime = next((d for d in range(3, limit + 1, 2) if self.n % d == 0), None)
        if prime is None:
            return [1] * size, "reference", limit
        denominator = 1 << ((prime.bit_length() - 1) // 2)
        numerator = min(denominator, envelope)
        actual = native_weights(prime, self.shifts, basis)
        residual = [size * denominator * mass - 2 * prime * (denominator - numerator)
                    for mass in actual]
        assert min(residual) >= 0 and sum(residual) == 2 * prime * size * numerator
        return residual, "native", prime

    def sample(self, rows, rng, stats):
        basis, combinations = parity_basis(rows)
        weights, kind, searched = self.branch(basis, 1 + rng.randrange(self.ticket_size))
        stats[kind] += 1
        stats["max trial"] = max(stats["max trial"], searched)
        ticket = rng.randrange(sum(weights))
        for z, mass in enumerate(weights):
            if ticket < mass:
                return encode(z, combinations)
            ticket -= mass
        raise AssertionError("invalid native mass")


def sample_tensor(n, shifts, probes, rng=None, stats=None):
    """Return the signed reports for (twist vector, binary nonnegative degree) probes."""
    if rng is None:
        rng = SystemRandom()
    if stats is None:
        stats = Counter()
    native = NativeParities(n, shifts)
    rows, corrections = [], []
    for twists, degree in probes:
        if len(twists) != len(shifts) or any(x not in (-1, 1) for x in twists):
            raise ValueError("one twist sign per shift required")
        mask = sample_connected(len(shifts), degree, rng, stats)
        rows.append(mask)
        twist_mask = sum(1 << i for i, sign in enumerate(twists) if sign == -1)
        corrections.append((mask & twist_mask).bit_count() % 2)
    result = native.sample(rows, rng, stats)
    return tuple(1 - 2 * (((result >> i) & 1) ^ c) for i, c in enumerate(corrections))
