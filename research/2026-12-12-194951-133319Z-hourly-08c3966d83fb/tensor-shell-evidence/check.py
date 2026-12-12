"""Exact finite controls for stationary repair and native parity contraction."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from random import Random
import json

from tensor_masks import residual_counts, sample_mixing, weight_counts


def direct_word_check():
    cases = words = atoms = 0
    for size in range(1, 6):
        for degree in range(7):
            actual = Counter()
            for word in product(range(size), repeat=degree):
                mask = 0
                for i in word:
                    mask ^= 1 << i
                actual[mask] += 1
                words += 1
            shells = weight_counts(size, degree)
            for mask in range(1 << size):
                weight = mask.bit_count()
                assert actual[mask] * comb(size, weight) == shells[weight]
                atoms += 1
            cases += 1
    return dict(cases=cases, ordered_words=words, mask_comparisons=atoms)


class GateTape(Random):
    def __init__(self, zeros, seed):
        super().__init__(seed)
        self.zeros = zeros

    def getrandbits(self, k):
        if k == 1 and self.zeros:
            self.zeros -= 1
            return 0
        return super().getrandbits(k)


def repair_check():
    cases = atoms = 0
    for size in (3, 4, 5):
        for degree in (10 * size * size + 1, 10 * size * size + 2):
            raw = weight_counts(size, degree)
            residual = residual_counts(size, degree)
            denom = size ** degree
            gamma = Fraction(1, 1 << (degree // (2 * size)))
            total = sum(residual)
            for mask in range(1 << size):
                j = mask.bit_count()
                copies = comb(size, j)
                ref = Fraction(int(j % 2 == degree % 2), 1 << (size - 1))
                target = Fraction(raw[j], denom * copies)
                correction = Fraction(residual[j], total * copies)
                assert (1 - gamma) * ref + gamma * correction == target
                if ref:
                    assert abs(target / ref - 1) <= gamma
                atoms += 1
            cases += 1
    stats = Counter()
    for rng in (Random(0), GateTape(91 // 6, 7)):
        assert sample_mixing(3, 91, rng, stats).bit_count() % 2 == 1
    assert stats["reference"] == stats["residual"] == 1
    for degree in range(11):
        assert sample_mixing(1, degree, Random(0), stats) == degree % 2
        shells = weight_counts(2, degree)
        for mask in range(4):
            count = Fraction(shells[mask.bit_count()], comb(2, mask.bit_count()))
            want = (int(mask == 0) if not degree else
                    (2 ** (degree - 1)) * int(mask.bit_count() % 2 == degree % 2))
            assert count == want
    return dict(cases=cases, masks=atoms, forced=dict(stats))


def latent(prime):
    out = Counter()
    for x in range(prime):
        raw = [0 if (x - i) % prime == 0 else
               (1 if pow((x - i) % prime, (prime - 1) // 2, prime) == 1 else -1)
               for i in range(4)]
        for signs in product(*[(1, -1) if v == 0 else (v,) for v in raw]):
            out[signs] += Fraction(1, prime * (2 ** raw.count(0)))
    assert sum(out.values()) == 1
    return out


def parity(mask, signs, twists):
    answer = 1
    for index, (sign, twist) in enumerate(zip(signs, twists)):
        if (mask >> index) & 1:
            answer *= sign * twist
    return answer


def mask_law(size, degree):
    shells = weight_counts(size, degree)
    return {m: Fraction(shells[m.bit_count()], size ** degree * comb(size, m.bit_count()))
            for m in range(1 << size) if shells[m.bit_count()]}


def true_mean(signs, twists):
    return Fraction(sum(v * w for v, w in zip(signs, twists)), len(signs))


def field_check():
    first, second = (1, -1, -1, 1), (-1, 1, -1, 1)
    fair = tuple(product((1, -1), repeat=4))
    scalar = joint = 0
    for prime in (11, 17, 29, 43):
        physical = latent(prime)
        for degree in (0, 1, 2, 3, 6, 12):
            masks = mask_law(4, degree)
            exact = sum(prob * true_mean(z, first) ** degree for z, prob in physical.items())
            projected = sum(prob * w * parity(m, z, first) for z, prob in physical.items()
                            for m, w in masks.items())
            assert projected == exact
            reference = sum(true_mean(z, first) ** degree for z in fair) / len(fair)
            assert (exact - reference) ** 2 * prime <= 9
            scalar += 1
        laws = mask_law(4, 2), mask_law(4, 3)
        result = Counter()
        for z, pz in physical.items():
            for m, u in laws[0].items():
                for k, v in laws[1].items():
                    result[parity(m, z, first), parity(k, z, second)] += pz * u * v
        for a, b in product((-1, 1), repeat=2):
            target = sum(pz * (1 + a * true_mean(z, first) ** 2) *
                         (1 + b * true_mean(z, second) ** 3) / 4
                         for z, pz in physical.items())
            assert target == result[a, b]
            joint += 1
    return dict(scalar_comparisons=scalar, joint_atoms=joint)


def huge_draws():
    rng, degree = Random(20261212), (1 << 1024) + 1
    stats = Counter()
    for size in (3, 7, 16):
        for _ in range(6):
            m = sample_mixing(size, degree, rng, stats)
            assert m < 1 << size and m.bit_count() % 2 == 1
    return dict(degree_bits=degree.bit_length(), counters=dict(stats))


if __name__ == "__main__":
    print(json.dumps(dict(direct=direct_word_check(), repair=repair_check(),
                          native=field_check(), binary=huge_draws()), indent=2, sort_keys=True))
