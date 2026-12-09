"""Compare a weighted window reading with the full ring on a small known example."""

from fractions import Fraction
from math import isqrt

import numpy as np

from square_window_periodization import square_window_probability


def uniform_sum_coefficients(side, repetitions):
    weights = np.array([1], dtype=np.int64)
    for _ in range(repetitions):
        prefix = np.r_[np.int64(0), np.cumsum(np.pad(weights, (0, side - 1)))]
        end = np.arange(1, len(prefix))
        weights = prefix[end] - prefix[np.maximum(0, end - side)]
    return weights


def window_counts(histogram, width):
    extended = np.r_[histogram, histogram[:width - 1]]
    prefix = np.r_[np.int64(0), np.cumsum(extended)]
    return prefix[width:] - prefix[:-width]


def main():
    p, q = 1009, 1223
    modulus, width = p * q, 550
    side, repetitions, dilation = 4 * (1 + isqrt(modulus)), 4, 32
    denominator = side**repetitions
    indices = np.arange(modulus, dtype=np.int64)
    full = np.bincount(indices**2 % modulus, minlength=modulus)

    weights = uniform_sum_coefficients(side, repetitions)
    assert int(weights.sum()) == denominator
    numerators = 1 + 2 * np.arange(len(weights), dtype=np.int64)
    roots = numerators * pow(dilation, -1, modulus) % modulus
    weighted = np.zeros(modulus, dtype=np.int64)
    np.add.at(weighted, roots**2 % modulus, weights)

    # Folding the histogram measures just the nonconstant modes of each factor.
    for factor in (p, q):
        folded = weighted.reshape(-1, factor).sum(axis=0) / denominator
        target = full.reshape(-1, factor).sum(axis=0) / modulus
        relative = np.fft.fft(folded - target)[1:] / np.fft.fft(target)[1:]
        print(f"Modulus {factor}, maximum relative complex error {max(abs(relative)):.9g}")

    reflected = -indices % modulus
    computed_twice = window_counts(weighted + weighted[reflected], width)
    target_twice = window_counts(full + full[reflected], width)
    assert int(max(computed_twice)) * modulus < 2**63
    for x in (0, 12345, modulus - 1):
        expected = sum(square_window_probability(
            modulus, x, width, dilation, side, repetitions, arm, odd_numerators=True
        ) for arm in (1, -1)) / 2
        assert Fraction(int(computed_twice[x]), 2 * denominator) == expected

    computed_sign = np.sign(computed_twice * modulus - 2 * denominator * width)
    target_sign = np.sign(target_twice - 2 * width)
    selected = abs(target_twice - 2 * width) >= 10
    agreeing = (computed_sign == target_sign) & selected
    error = computed_twice * (modulus / (2 * denominator)) - target_twice / 2
    print(f"Mean absolute count error {np.mean(abs(error)):.6f}")
    print(f"Threshold agreement {agreeing.sum()}/{selected.sum()} "
          f"({agreeing.sum() / selected.sum():.4%}) on starts with margin at least 5")
    for label, signs in (("full", target_sign), ("computed", computed_sign)):
        coefficients = abs(np.fft.rfft(signs)) / modulus
        coefficients[0] = 0
        rank = 1 + np.count_nonzero(coefficients > coefficients[q])
        print(f"{label} threshold, |coefficient[{q}]|={coefficients[q]:.8f}, "
              f"rank {rank} among positive frequencies")


if __name__ == "__main__":
    main()
