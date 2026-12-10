import unittest
from factor_baselines import random_gcd,rho_floyd


class BaselineTests(unittest.TestCase):
    def test_find_verified_factor(self):
        for n in (15,35,77,121,101*113):
            for seed in range(10):
                for r in (random_gcd(n,seed,10000),rho_floyd(n,seed,10000)):
                    self.assertIsNotNone(r['factor'])
                    self.assertEqual(n%r['factor'],0)
    def test_capped(self):
        self.assertIsNone(random_gcd(101,1,100)['factor'])
        self.assertIsNone(rho_floyd(101,1,100,10)['factor'])
        with self.assertRaises(ValueError):
            rho_floyd(15,1,0)


if __name__=='__main__': unittest.main()
