import math
import unittest
from distributed_gcd_sampling import run


class SamplingTest(unittest.TestCase):
    def test_exact_probability_and_partition(self):
        p, q = 3, 5
        n = p * q
        exact = sum(math.gcd(a, n) > 1 for a in range(1, n)) / (n - 1)
        result = run(p, q, 3, 25, 4)
        self.assertEqual(result['theoretical_rate'], exact)
        self.assertEqual(result['total_samples'], 75)
        self.assertEqual(result['hits'], sum(sum(g['factor_hits'].values()) for g in result['groups']))
        self.assertEqual(result, run(p, q, 3, 25, 4))
        self.assertEqual(result, run(p, q, 3, 25, 4, processes=2))

    def test_invalid_inputs(self):
        for args in [(4, 5, 1, 1, 0), (3, 3, 1, 1, 0), (3, 5, 0, 1, 0), (3, 5, 1, 1, 0, 0)]:
            with self.assertRaises(ValueError):
                run(*args)


if __name__ == '__main__':
    unittest.main()
