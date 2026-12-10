import unittest
from correlation_estimation_study import study


class EstimationStudyTests(unittest.TestCase):
    def test_seeded_reproducibility_and_accounting(self):
        a=study(11,13,[10,100],10,42)
        b=study(11,13,[10,100],10,42)
        self.assertEqual(a,b)
        self.assertEqual(a['actual_C1_oracle'],99)
        for r in a['results']:
            for k in ('exact_C_count','factor_from_rounded_estimate_count','factor_from_any_direct_gcd_count'):
                self.assertLessEqual(r[k],r['trials'])
    def test_invalid(self):
        with self.assertRaises(ValueError):study(11,11,[10],10,42)


if __name__=='__main__':unittest.main()
