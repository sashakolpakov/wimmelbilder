import unittest
from montgomery_ecm import Arithmetic,search


def affine_add(P,Q,n,A):
    if P is None:return Q
    if Q is None:return P
    x,y=P; u,v=Q
    if x==u and (y+v)%n==0:return None
    if x==u:
        slope=(3*x*x+2*A*x+1)*pow(2*y,-1,n)%n
    else:slope=(v-y)*pow(u-x,-1,n)%n
    rx=(slope*slope-A-x-u)%n
    return (rx,(slope*(x-rx)-y)%n)


class MontgomeryTests(unittest.TestCase):
    def test_ladder_against_affine_curve(self):
        n=101; A=5
        ring=Arithmetic(n,(A+2)*pow(4,-1,n)%n)
        points=[(x,y) for x in range(n) for y in range(1,n)
                if (y*y-x*x*x-A*x*x-x)%n==0]
        for P in points[::7]:
            expected=None
            for k in range(1,30):
                expected=affine_add(expected,P,n,A)
                X,Z=ring.ladder(k,(P[0],1))
                if expected is None:self.assertEqual(Z,0)
                else:
                    self.assertNotEqual(Z,0)
                    self.assertEqual(X*pow(Z,-1,n)%n,expected[0])
    def test_verified_factors(self):
        for n in (15,35,77,143,101*113,1009*1013):
            successes=0
            for seed in range(10):
                r=search(n,20,10,seed)
                if r['factor']:
                    self.assertEqual(n%r['factor'],0)
                    self.assertTrue(1<r['factor']<n)
                    successes+=1
            self.assertGreater(successes,0)
    def test_invalid(self):
        with self.assertRaises(ValueError):search(10)


if __name__=='__main__':unittest.main()
