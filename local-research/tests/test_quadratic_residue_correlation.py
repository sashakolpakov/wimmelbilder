import math
import unittest
from quadratic_residue_correlation import jacobi,direct_count,run,random_factor_search


class QuadraticCorrelationTests(unittest.TestCase):
    def test_jacobi_euler_and_root_identity(self):
        for p,q in ((3,5),(5,7),(11,13),(17,19)):
            n=p*q
            for a in range(1,n):
                sp=0 if a%p==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
                sq=0 if a%q==0 else (1 if pow(a,(q-1)//2,q)==1 else -1)
                self.assertEqual(jacobi(a,n),sp*sq)
                if sp*sq==-1:
                    c=direct_count(n,a)
                    candidate=(n-c)//2
                    self.assertIn(candidate,(p,q))
    def test_public_run(self):
        for n in (15,35,77,143,101*113):
            result=run(n)
            if result['exit']=='factor_in_selection':
                self.assertEqual(n%result['selection']['factor'],0)
            else:
                self.assertTrue(result['factor_verified'])
    def test_no_assumption_on_input_correctness(self):
        with self.assertRaises(ValueError):
            run(10)
        self.assertIn(run(11*13,max_n=100)['exit'],('direct_count_skipped','factor_in_selection'))

    def test_random_search_returns_verified_factors_or_explicit_cap(self):
        for n in (15,35,77,143,101*113):
            for seed in range(10):
                result=random_factor_search(n,seed,100,10000)
                self.assertIsNotNone(result['factor'])
                self.assertEqual(n%result['factor'],0)
        self.assertIn(random_factor_search(101,2,2,3)['exit'],('selection_cap','sample_cap'))


if __name__=='__main__': unittest.main()
