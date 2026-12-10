import math
import unittest
from period_lcm_factor import prime_powers,modular_pow_count,search


class PeriodLcmTests(unittest.TestCase):
    def test_powers_encode_lcm(self):
        for b in range(2,40):
            self.assertEqual(math.prod(x for _,x in prime_powers(b)),math.lcm(*range(1,b+1)))
    def test_binary_modular_pow(self):
        for n in (15,101,143):
            for b in range(2,10):
                for e in range(1,20):
                    self.assertEqual(modular_pow_count(b,e,n)[0],pow(b,e,n))
    def test_factor_and_collision(self):
        for checkpoint in (False,True):
            r=search(101*113,16,2,checkpoint)
            self.assertEqual(r['factor'],113)
        r=search(101*113,100,2,False)
        self.assertIsNone(r['factor'])
        self.assertEqual(r['exit'],'both_or_all_factors_collide')
        r=search(101*113,100,2,True)
        self.assertIn(r['factor'],(101,113))


if __name__=='__main__': unittest.main()
