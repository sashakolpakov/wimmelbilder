import unittest
from prime_index_resonance import analyze


class PrimeIndexTest(unittest.TestCase):
    def test_candidate_verification(self):
        result = analyze(11, 13, 30, top=15)
        for peak in result['peaks']:
            for f in peak['verified_factors']:
                self.assertEqual(143 % f, 0)
        self.assertGreaterEqual(result['prime_sieve_limit'], 113)
        self.assertLessEqual(result['prime_sieve_limit'], 142)

    def test_shuffled_deterministic(self):
        a = analyze(11, 13, 30, mode='shuffled', seed=7)
        b = analyze(11, 13, 30, mode='shuffled', seed=7)
        self.assertEqual(a['peaks'], b['peaks'])

    def test_validation(self):
        with self.assertRaises(ValueError):
            analyze(11, 13, 1000)


if __name__ == '__main__':
    unittest.main()
