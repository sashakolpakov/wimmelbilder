import unittest
from benchmark_hard_periods import largest_prime_factor


class HardPeriodHelpersTest(unittest.TestCase):
    def test_largest_prime_factor(self):
        for n,expected in ((1,1),(2,2),(16,2),(2*3*101,101),(97,97),(1008,7)):
            self.assertEqual(largest_prime_factor(n),expected)


if __name__=='__main__':unittest.main()
