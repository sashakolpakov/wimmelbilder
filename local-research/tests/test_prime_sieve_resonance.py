import unittest
from prime_sieve_resonance import wheel


class WheelTest(unittest.TestCase):
    def test_wheel_and_gaps(self):
        w = wheel([2, 3, 5])
        self.assertEqual(w['period'], 30)
        self.assertEqual(w['allowed_residues'], [1, 7, 11, 13, 17, 19, 23, 29])
        self.assertEqual(w['cyclic_gaps'], [6, 4, 2, 4, 2, 4, 6, 2])
        self.assertEqual(sum(w['cyclic_gaps']), w['period'])

    def test_validation(self):
        for primes in ([], [2, 2], [4, 5]):
            with self.assertRaises(ValueError):
                wheel(primes)


if __name__ == '__main__':
    unittest.main()
