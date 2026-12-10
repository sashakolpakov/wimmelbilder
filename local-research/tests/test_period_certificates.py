import copy
import unittest
from period_certificates import produce,verify


class PeriodCertificateTests(unittest.TestCase):
    def test_all_three_cases(self):
        for n,bound,base,expected in ((101*113,3,2,'no_prime_order_divides_M'),
                                      (101*113,10,2,'proper_factor'),
                                      (101*113,100,2,'all_factors_divide_residue')):
            cert=produce(n,bound,base)
            self.assertEqual(cert['classification'],expected)
            self.assertTrue(verify(cert))
    def test_tampering(self):
        cert=produce(101*113,10,2)
        for key in ('N','bound','base','base_gcd','residue','gcd','prime_powers','modular_multiplications'):
            altered=copy.copy(cert)
            altered[key]+=1
            self.assertFalse(verify(altered),key)
        altered=copy.copy(cert); altered['classification']='no_prime_order_divides_M'
        self.assertFalse(verify(altered))

    def test_nonunit_base_gives_own_factor(self):
        cert=produce(101*113,3,101)
        self.assertEqual(cert['classification'],'base_reveals_factor')
        self.assertEqual(cert['base_gcd'],101)


if __name__=='__main__': unittest.main()
