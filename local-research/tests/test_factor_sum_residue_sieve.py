import unittest
from factor_sum_residue_sieve import sieve, direct, verify_sum, interval


class FactorSumSieveTest(unittest.TestCase):
    def test_exact_discriminant(self):
        self.assertIn(verify_sum(101*113,214),(101,113))
        self.assertIsNone(verify_sum(101*113,216))

    def test_small_factor_exit(self):
        self.assertEqual(sieve(3*101)['factor'],3)

    def test_balanced_pairs(self):
        for p,q in ((11,13),(101,113),(101,173),(1009,1901)):
            n=p*q
            lo,hi=interval(n)
            self.assertTrue(lo <= p+q < hi)
            for result in (sieve(n),direct(n)):
                self.assertIsNotNone(result['factor'],result)
                self.assertEqual(n%result['factor'],0)

    def test_reject_invalid(self):
        with self.assertRaises(ValueError):
            sieve(10)


if __name__=='__main__':
    unittest.main()
