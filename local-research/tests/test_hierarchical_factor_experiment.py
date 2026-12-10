import unittest
from hierarchical_factor_experiment import factor


class HierarchicalFactorTest(unittest.TestCase):
    def test_find_both_factors_and_whole_product_case(self):
        for n in (15, 77, 101*113, 101*101):
            for block in (1, 8, 128):
                result = factor(n, block)
                a, b = result['factors']
                self.assertEqual(a*b, n)
                self.assertGreater(a, 1)
                self.assertLess(a, n)

    def test_prime_and_invalid(self):
        self.assertIsNone(factor(101, 16)['factors'])
        with self.assertRaises(ValueError):
            factor(15, 0)

    def test_batch_containing_multiple_factors_is_split(self):
        result = factor(30, 20)
        self.assertEqual(result['factors'][0] * result['factors'][1], 30)
        self.assertGreater(result['descent_nodes'], 0)


if __name__ == '__main__':
    unittest.main()
