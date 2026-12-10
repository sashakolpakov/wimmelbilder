import unittest
from compact_period_experiment import correlation_direct,recover_from_c1
from crt_count_dimensions import calculate


class CRTCountTests(unittest.TestCase):
    def test_exact_reconstruction(self):
        for n in (15,35,77,143,101*113):
            expected=correlation_direct(n,1)[0]
            for mode in ('shared','independent'):
                r=calculate(n,mode)
                self.assertEqual(r['reconstructed_C1'],expected)
                self.assertEqual(r['coordinate_product']>n,True)
                self.assertEqual(recover_from_c1(n,expected)[0]*recover_from_c1(n,expected)[1],n)
    def test_reject(self):
        with self.assertRaises(ValueError):calculate(10)


if __name__=='__main__':unittest.main()
