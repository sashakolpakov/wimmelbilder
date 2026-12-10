import math
import unittest
import numpy as np
from ramanujan_spectrum import oracle_value, analyze


class RamanujanTests(unittest.TestCase):
    def test_exact_oracle_fft(self):
        for p,q in ((3,5),(5,7),(11,13)):
            out=analyze(p,q,100)
            self.assertLess(out['max_absolute_fft_error_against_factor_oracle'],1e-8)
            for k in range(p*q):
                value=sum(np.exp(-2j*np.pi*k*x/(p*q)) for x in range(p*q) if math.gcd(x,p*q)==1)
                self.assertAlmostEqual(value.real,oracle_value(p,q,k),places=8)
    def test_peak_labels_verify(self):
        out=analyze(11,13,10)
        self.assertTrue(all(x['factor'] in (11,13) for x in out['top_nonzero_peaks']))


if __name__=='__main__': unittest.main()
