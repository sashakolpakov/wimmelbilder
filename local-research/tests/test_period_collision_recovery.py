import unittest
from period_collision_recovery import search
from period_certificates import produce


class CollisionRecoveryTests(unittest.TestCase):
    def test_same_merged_period_separates_some_bases(self):
        n=101*113
        self.assertEqual(produce(n,25,2)['gcd'],n)
        self.assertEqual(produce(n,25,3)['gcd'],n)
        self.assertEqual(search(n,25,2)['exit'],'collision_without_split')
        result=search(n,25,3)
        self.assertEqual(result['factor'],101)
        self.assertEqual(n%result['factor'],0)
    def test_other_inputs(self):
        for n in (15,35,77,143,101*113):
            for b in (3,10,25):
                for a in range(2,12):
                    result=search(n,b,a)
                    if result['factor'] is not None:
                        self.assertTrue(1<result['factor']<n)
                        self.assertEqual(n%result['factor'],0)
    def test_cap(self):
        with self.assertRaises(ValueError):
            search(77,200001,2)


if __name__=='__main__': unittest.main()
