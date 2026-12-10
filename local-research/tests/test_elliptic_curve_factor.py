import unittest
from elliptic_curve_factor import Curve,search


class EllipticCurveTests(unittest.TestCase):
    def test_group_law_on_small_prime_field(self):
        n=101;a=2;b=3
        points=[(x,y) for x in range(n) for y in range(n) if (y*y-x*x*x-a*x-b)%n==0]
        curve=Curve(n,a,{'gcd_calls':0,'point_additions':0,'inversions':0})
        for P in points[::5]:
            self.assertIsNone(curve.add(P,(P[0],(-P[1])%n)))
            self.assertEqual(curve.mul(0,P),None)
            self.assertEqual(curve.mul(1,P),P)
            self.assertEqual(curve.mul(2,P),curve.add(P,P))
            for Q in points[::11]:
                R=curve.add(P,Q)
                if R is not None:
                    self.assertEqual((R[1]*R[1]-R[0]**3-a*R[0]-b)%n,0)
                for T in points[::29]:
                    self.assertEqual(curve.add(curve.add(P,Q),T),curve.add(P,curve.add(Q,T)))
    def test_verified_factors_across_seeds(self):
        for n in (15,35,77,143,101*113,1009*1013):
            successes=0
            for seed in range(10):
                r=search(n,20,10,seed)
                if r['factor'] is not None:
                    self.assertTrue(1<r['factor']<n)
                    self.assertEqual(n%r['factor'],0)
                    successes+=1
            self.assertGreater(successes,0)
    def test_invalid(self):
        with self.assertRaises(ValueError):
            search(10)


if __name__=='__main__':unittest.main()
