import unittest
from period_stage2 import search


class Stage2Tests(unittest.TestCase):
    def test_find_verified_factor(self):
        for n in (607*1019,101*113,1009*1013):
            for mode,param in (('minus',2),('lucas',3)):
                r=search(n,10,103,mode,param)
                if r['factor']:
                    self.assertTrue(1<r['factor']<n)
                    self.assertEqual(n%r['factor'],0)
        r=search(607*1019,10,103,'minus',2)
        self.assertEqual(r['exit'],'stage2')
        self.assertEqual(r['factor'],607)
    def test_bounds(self):
        with self.assertRaises(ValueError):
            search(77,10,9)

    def test_batch_collision_is_recovered(self):
        result=search(11*23,3,43,'minus',2,16)
        self.assertEqual(result['exit'],'stage2_collision_recovery')
        self.assertIn(result['factor'],(11,23))
        self.assertGreater(result['batch_collision_rechecks'],0)


if __name__=='__main__': unittest.main()
