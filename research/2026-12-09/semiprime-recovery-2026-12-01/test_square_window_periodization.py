import unittest
from fractions import Fraction
from math import comb

from square_window_periodization import square_window_probability


def direct_square_histogram(modulus, dilation, side, repetitions, multiplier, odd_numerators):
    """Convolve the counts directly, then map every possible sum into the ring."""
    weights = [1]
    for _ in range(repetitions):
        updated = [0] * (len(weights) + side - 1)
        for w, weight in enumerate(weights):
            for digit in range(side):
                updated[w + digit] += weight
        weights = updated
    inverse = pow(dilation, -1, modulus)
    counts = [0] * modulus
    for w, weight in enumerate(weights):
        numerator = 1 + 2 * w if odd_numerators else w
        counts[multiplier * (numerator * inverse)**2 % modulus] += weight
    return counts


class SquareWindowPeriodizationTests(unittest.TestCase):
    def compare_windows(self, modulus, dilation, side, repetitions, multiplier,
                        starts, widths, odd_numerators=False):
        counts = direct_square_histogram(modulus, dilation, side, repetitions,
                                         multiplier, odd_numerators)
        for start in starts:
            for width in widths:
                expected = sum(counts[(start + i) % modulus] for i in range(width))
                params = (modulus, start, width, dilation, side, repetitions, multiplier)
                self.assertEqual(square_window_probability(*params, odd_numerators=odd_numerators),
                                 Fraction(expected, side**repetitions), params)

    def test_every_small_window(self):
        for modulus in (9, 15):
            for dilation, side, repetitions, multiplier in (
                (1, 2, 1, 1), (2, 1, 7, -1), (4, 3, 4, -1), (8, 5, 2, 7)
            ):
                self.compare_windows(modulus, dilation, side, repetitions, multiplier,
                                     range(modulus), range(1, modulus + 1))

    def test_wrapping_and_singular_progressions(self):
        for modulus, dilation, side, repetitions, multiplier in (
            (35, 4, 6, 6, -3), (77, 8, 19, 4, -5), (143, 8, 29, 5, 3)
        ):
            self.compare_windows(modulus, dilation, side, repetitions, multiplier,
                                 (-modulus - 2, 0, 1, modulus // 2, modulus - 1, modulus + 2),
                                 (1, 2, 5, modulus // 2, modulus - 1, modulus))

    def test_odd_numerators_every_small_window(self):
        for modulus in (9, 15):
            for dilation in (1, 2, 4, 8):
                for side, repetitions, multiplier in ((1, 7, -1), (2, 3, -1), (4, 1, 7)):
                    self.compare_windows(modulus, dilation, side, repetitions, multiplier,
                                         range(modulus), range(1, modulus + 1),
                                         odd_numerators=True)

    def test_odd_numerators_cross_buckets(self):
        for dilation in (1, 2, 8, 16):
            for multiplier in (3, -5):
                self.compare_windows(143, dilation, 14, 5, multiplier,
                                     (-144, 0, 47, 142, 145), (1, 2, 23, 72, 143),
                                     odd_numerators=True)

    def test_long_progression(self):
        modulus = (1 << 260) - 1
        side = (1 << 125) + 123
        repetitions = 4
        # Every square is below modulus. The accepted sums end inside bucket 1.
        cutoff = side + side // 3
        accepted = comb(cutoff + repetitions, repetitions) - repetitions * comb(
            cutoff - side + repetitions, repetitions)
        self.assertEqual(square_window_probability(modulus, 0, cutoff**2 + 1,
                                                  1, side, repetitions),
                         Fraction(accepted, side**repetitions))
        self.assertEqual(square_window_probability(modulus, 0, (2 * cutoff + 1)**2 + 1,
                                                  1, side, repetitions, odd_numerators=True),
                         Fraction(accepted, side**repetitions))

    def test_domain(self):
        for params in ((9, 0, 1, 2, 4, 3), (9, 0, 1, 2, 0, 3),
                       (9, 0, 1, 2, 4, 0), (9, 0, 1, 3, 1, 4),
                       (9, 0, 1, 2, 2, 2, 3), (9, 0, 1, 2, 1, 2, 2)):
            with self.subTest(params=params), self.assertRaises(ValueError):
                square_window_probability(*params)
        # Maximum odd numerator equals the modulus.
        with self.assertRaises(ValueError):
            square_window_probability(9, 0, 1, 1, 3, 2, odd_numerators=True)


if __name__ == "__main__":
    unittest.main()
