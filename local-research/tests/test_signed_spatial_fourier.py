import math
import unittest
import numpy as np
from signed_spatial_fourier import audit
from quadratic_residue_correlation import jacobi


class SignedSpatialTests(unittest.TestCase):
    def test_exact_finite_support(self):
        for p,q in ((3,5),(5,7),(11,13),(17,19)):
            n=p*q
            d=next(x for x in range(2,n) if jacobi(x,n)==-1)
            result=audit(p,q,d,samples=100)
            self.assertTrue(result['observed_support_matches_oracle'])
            self.assertLess(result['max_peak_magnitude_error'],1e-8)
            self.assertEqual(result['nonzero_bin_count'],result['oracle_expected_nonzero_bin_count'])

    def test_exact_source_law_including_nonunits(self):
        for p,q in ((3,5),(5,7),(11,13)):
            n=p*q
            d=next(x for x in range(2,n) if jacobi(x,n)==-1)
            named=p if pow(d,(p-1)//2,p)==1 else q
            counts=[0]*n
            for r in range(n):
                for b in (0,1):
                    counts[(r*r*(d if b else 1))%n]+=1
            for x,count in enumerate(counts):
                v=x%named
                char=0 if v==0 else (1 if pow(v,(named-1)//2,named)==1 else -1)
                self.assertEqual(count,2*(1+char),(p,q,d,x))


if __name__=='__main__':unittest.main()
