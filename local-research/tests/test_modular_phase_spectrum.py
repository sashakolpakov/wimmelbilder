import unittest
import numpy as np
from modular_phase_spectrum import analyze, prime_weights


class PhaseSpectrumTest(unittest.TestCase):
    def test_gauss_sum_full_period(self):
        # For odd squarefree N the complete quadratic Gauss transform has
        # equal magnitude sqrt(N) at every frequency.
        result = analyze(11, 13, 143, top=100)
        amplitudes = [p['amplitude'] for p in result['peaks']]
        np.testing.assert_allclose(amplitudes, np.sqrt(143), rtol=1e-12, atol=1e-12)
        for peak in result['peaks']:
            for factor in peak['verified_factors']:
                self.assertEqual(143 % factor, 0)

    def test_modes_and_invalid_input(self):
        for mode in ('quadratic', 'linear', 'random', 'prime_quadratic', 'shuffled_quadratic'):
            result = analyze(11, 13, 30, mode=mode)
            self.assertEqual(result['mode'], mode)
            self.assertEqual(result['length'], 30)
        with self.assertRaises(ValueError):
            analyze(11, 13, 144)

    def test_prime_weights_and_shuffling(self):
        weights = prime_weights(12)
        self.assertEqual(list(np.flatnonzero(weights)), [2, 3, 5, 7, 11])
        result = analyze(11, 13, 64, mode='shuffled_quadratic', seed=5)
        again = analyze(11, 13, 64, mode='shuffled_quadratic', seed=5)
        self.assertEqual(result['peaks'], again['peaks'])


if __name__ == '__main__':
    unittest.main()
