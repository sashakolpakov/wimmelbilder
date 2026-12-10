import unittest
from semiprime_spectrum import analyze


class SpectrumTests(unittest.TestCase):
    def test_full_period_and_peaks(self):
        result = analyze(11, 13, 143, top=142)
        self.assertEqual(result['nontrivial_gcd_hits'], 11 + 13 - 2)
        for diagnostic in result['oracle_fundamentals']:
            self.assertGreater(diagnostic['amplitude'], 0)
        recovered = {f for peak in result['top_peaks'] for f in peak['verified_factors_from_floor_or_ceil']}
        self.assertEqual(recovered, {11, 13})

    def test_short_window_can_have_no_signal(self):
        result = analyze(101, 113, 64)
        self.assertEqual(result['nontrivial_gcd_hits'], 0)
        self.assertEqual(result['top_peaks'], [])
        self.assertTrue(all(item['rank'] is None for item in result['oracle_fundamentals']))

    def test_input_validation(self):
        with self.assertRaises(ValueError):
            analyze(4, 5, 10)
        with self.assertRaises(ValueError):
            analyze(3, 5, 16)


if __name__ == '__main__':
    unittest.main()
