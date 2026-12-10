import unittest
from multibase_period_recovery import run


class MultiBaseTests(unittest.TestCase):
    def test_return_is_verified_or_cap(self):
        for n in (15,35,77,143,101*113):
            for b in (3,10,25):
                out=run(n,b,4,42)
                self.assertLessEqual(out['bases_tested'],4)
                self.assertEqual(sum(out['outcomes'].values()),out['bases_tested'])
                if out['factor']:
                    self.assertTrue(1<out['factor']<n)
                    self.assertEqual(n%out['factor'],0)


if __name__=='__main__':unittest.main()
