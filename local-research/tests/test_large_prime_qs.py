import unittest
from relation_study.large_prime_qs import analyze


class LargePrimeQSTests(unittest.TestCase):
    def test_accounting_and_verified_relations(self):
        n=1009*1901
        smooth=analyze(n,31,31,1000)
        partial=analyze(n,31,1000,1000)
        for r in (smooth,partial):
            self.assertEqual(r['candidates_tested'],1000)
            self.assertEqual(r['full_smooth']+r['single_large_partials']+r['rejected'],1000)
            self.assertEqual(r['relation_count'],r['full_smooth']+r['paired_relations'])
            self.assertEqual(r['single_large_partials'],2*r['paired_relations']+r['unmatched_partials'])
            self.assertEqual(r['dependencies'],r['verified_dependencies'])
            self.assertEqual(r['dependencies'],r['relation_count']-r['relation_rank'])
            for k in ('factor_from_dependency','factor_from_direct_gcd'):
                if r[k] is not None:self.assertEqual(n%r[k],0)
        self.assertEqual(smooth['paired_relations'],0)
        self.assertGreater(partial['paired_relations'],0)

    def test_invalid_input(self):
        with self.assertRaises(ValueError):analyze(15,31,20,10)
        with self.assertRaises(ValueError):analyze(121,31,31,10)


if __name__=='__main__':unittest.main()
