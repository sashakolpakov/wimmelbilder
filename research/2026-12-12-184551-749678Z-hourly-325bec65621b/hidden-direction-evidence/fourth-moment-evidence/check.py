"""Exact integer audit of the native and Fourier fourth moments, without a native oracle."""
from collections import Counter
from fractions import Fraction
from math import isqrt
import json


def prime(v):
    return v >= 2 and all(v % d != 0 for d in range(2, isqrt(v) + 1))


def extrema(records):
    low = min(records)
    high = max(records)
    return {name: dict(value=str(value), prime=ell, delta=delta)
            for name, (value, ell, delta) in [('minimum', low), ('maximum', high)]}


def check():
    primes = [ell for ell in range(7, 212, 4) if prime(ell)] + [239, 419, 811, 1019]
    data = {key: [] for key in ('second', 'fourth', 'absolute_mean_squared', 'spectral_fourth')}
    max_lists = Counter()
    largest_word_ratio = Fraction()
    templates = words = correlations = weight_comparisons = 0
    for ell in primes:
        assert prime(ell) and ell % 4 == 3
        n = ell - 1
        chi = [-1] * ell
        chi[0] = 0
        for x in range(1, ell):
            chi[x * x % ell] = 1
        for delta in (-1, 1):
            w = [int(chi[x] == -delta) * chi[(x+1) % ell] for x in range(ell)]
            vals = [0] + [sum((y * x % ell) * w[x] for x in range(1, ell)) for y in range(1, ell)]
            a = sum(abs(g) for g in vals)
            b = sum(g * g for g in vals)
            d = sum(g ** 4 for g in vals)
            assert a * a * d >= b ** 3
            signs = [1 if g > 0 else -1 for g in vals]
            sign_words = {
                'constant': [1] * ell,
                'legendre': chi,
                'native': signs,
                'flipped_fifths': [sgn if y % 5 else -sgn for y, sgn in enumerate(signs)],
            }
            energy = 0
            word_fourth = Counter()
            hits = Counter()
            for s in range(1, ell):
                shifted = [vals[s * y % ell] for y in range(1, ell)]
                raw = sum(g * gs for g, gs in zip(vals[1:], shifted, strict=True))
                energy += raw * raw
                if s != 1:
                    off = sum(w[y] * w[s * y % ell] for y in range(1, ell))
                    assert off * off <= 16 * ell
                    weight_comparisons += 1
                for key, word in sign_words.items():
                    score = sum(v * gs for v, gs in zip(word[1:], shifted, strict=True))
                    word_fourth[key] += score ** 4
                    hits[key] += int(2 * abs(score) >= a)
            values = dict(second=Fraction(b, n * ell ** 3), fourth=Fraction(d, n * ell ** 6),
                          absolute_mean_squared=Fraction(a * a, n * n * ell ** 3),
                          spectral_fourth=Fraction(energy, n * n * ell ** 6))
            for key, value in values.items():
                data[key].append((value, ell, delta))
            for key, value in word_fourth.items():
                ratio = Fraction(value, n * n * energy)
                assert ratio <= 1
                largest_word_ratio = max(largest_word_ratio, ratio)
                max_lists[key] = max(max_lists[key], hits[key])
            templates += 1
            words += len(sign_words)
            correlations += n * len(sign_words)
    return dict(primes=primes, templates=templates, tested_words=words,
                raw_template_word_correlations=correlations, off_diagonal_weight_checks=weight_comparisons,
                exact_normalized_extrema={key:extrema(records) for key, records in data.items()},
                maximum_actual_half_mean_lists=dict(max_lists), largest_fourth_inequality_ratio=str(largest_word_ratio))


if __name__ == '__main__':
    print(json.dumps(check(), indent=2, sort_keys=True))
