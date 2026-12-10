import unittest
from benchmark_bit_scaling import prime64


class PrimeTests(unittest.TestCase):
    def test_known_values_and_pseudoprimes(self):
        for n in (2,3,101,1000000007,4294967291):self.assertTrue(prime64(n),n)
        for n in (0,1,4,341,561,3215031751,4294967295):self.assertFalse(prime64(n),n)


if __name__=='__main__':unittest.main()
