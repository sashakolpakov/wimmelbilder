import random
import unittest
from relation_study.batch_smooth_partials import compare,screen


class BatchPartialTests(unittest.TestCase):
    def test_partial_and_full_records_equal(self):
        rng=random.Random(44)
        values=[1,4,36,101,2**9*101,31*101,2**6*3**3*997,101*103]+[rng.randrange(1,10000000) for _ in range(1000)]
        a,aa=screen(values,31,1000,'trial')
        b,bb=screen(values,31,1000,'tree')
        self.assertEqual(a,b)
        for r in (aa,bb):
            self.assertEqual(r['smooth']+r['single_large_partials']+r['rejected'],len(values))
        self.assertGreater(aa['single_large_partials'],0)
    def test_comparison(self):
        r=compare(1009*1901,97,1000,2000)
        self.assertTrue(r['outputs_exactly_equal'])
        self.assertEqual(r['trial']['single_large_partials'],r['tree']['single_large_partials'])


if __name__=='__main__':unittest.main()
