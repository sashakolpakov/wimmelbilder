import unittest
from lucas_period_factor import lucas_v_index,search


class LucasPeriodTests(unittest.TestCase):
    def test_doubling_against_recurrence(self):
        for n in (15,35,77,143):
            for P in range(1,8):
                v0,v1=2%n,P%n
                self.assertEqual(lucas_v_index(P,0,n)[0],v0)
                for k in range(1,80):
                    self.assertEqual(lucas_v_index(P,k,n)[0],v1)
                    v0,v1=v1,(P*v1-v0)%n
    def test_composition(self):
        for n in (15,77,143):
            for a in range(1,12):
                for b in range(1,12):
                    x=lucas_v_index(3,a,n)[0]
                    self.assertEqual(lucas_v_index(x,b,n)[0],lucas_v_index(3,a*b,n)[0])

    def test_prime_field_periods(self):
        for p in (3,5,7,11,13,17,19,23,29,31):
            for P in range(p):
                d=(P*P-4)%p
                if d==0:
                    continue
                legendre=1 if pow(d,(p-1)//2,p)==1 else -1
                self.assertEqual(lucas_v_index(P,p-legendre,p)[0],2%p,(p,P))
    def test_success_and_verified_failure(self):
        r=search(101*113,19,3,False)
        self.assertIn(r['factor'],(101,113))
        self.assertEqual((101*113)%r['factor'],0)
        self.assertEqual(search(5*13,10,3)['factor'],5)


if __name__=='__main__': unittest.main()
