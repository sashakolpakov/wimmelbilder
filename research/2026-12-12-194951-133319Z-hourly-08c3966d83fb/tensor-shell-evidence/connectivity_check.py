"""Enumerate the stopped endpoint-pair chain independently of its sampler."""

from collections import Counter
from fractions import Fraction
from random import Random
import json

from tensor_masks import sample_connected


def projected_law(size, degree):
    pending = {(tuple(range(size)), 0): Fraction(1)}
    result = Counter()
    for _ in range(degree):
        updated = Counter()
        for (classes, mask), mass in pending.items():
            for i in range(size):
                for j in range(size):
                    old, new = classes[j], classes[i]
                    merged = tuple(new if t == old else t for t in classes)
                    # Canonical labels keep only the component partition.
                    partition = tuple(merged.index(t) for t in merged)
                    pair_mass = mass / (size * size)
                    if len(set(partition)) == 1:
                        for t in range(1 << size):
                            if t.bit_count() % 2 == degree % 2:
                                result[t] += pair_mass / (1 << (size - 1))
                    else:
                        for endpoint in (i, j):
                            updated[partition, mask ^ (1 << endpoint)] += pair_mass / 2
        pending = updated
    for (_, mask), mass in pending.items():
        result[mask] += mass
    return result


def direct(size, degree):
    current = {0: Fraction(1)}
    for _ in range(degree):
        fresh = Counter()
        for mask, mass in current.items():
            for i in range(size):
                fresh[mask ^ (1 << i)] += mass / size
        current = fresh
    return current


def main():
    cases = atoms = 0
    for size in (1, 2, 3):
        for degree in range(5):
            target = direct(size, degree)
            actual = projected_law(size, degree)
            assert sum(actual.values()) == 1
            for mask in range(1 << size):
                assert actual[mask] == target.get(mask, 0)
                atoms += 1
            cases += 1
    degree, rng = (1 << 1024) + 1, Random(577215)
    runs = {}
    for size in (2, 3, 7, 16):
        counter = Counter()
        for _ in range(32):
            mask = sample_connected(size, degree, rng, counter)
            assert mask < 1 << size and mask.bit_count() % 2 == 1
        runs[size] = dict(counter)
    return dict(native_character_calls=0, exact_cases=cases, exact_mask_comparisons=atoms,
                degree_bits=degree.bit_length(), samples_per_size=32, binary=runs)


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
