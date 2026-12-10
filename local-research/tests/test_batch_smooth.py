import random
import unittest
from relation_study.batch_smooth import trial,tree,compare


class BatchSmoothTests(unittest.TestCase):
    def test_exact_residuals_and_records(self):
        rng=random.Random(44)
        values=[1,2,4,36,49,97,2**14*3**9,101*103]+[rng.randrange(1,10000000) for _ in range(1000)]
        for B in (3,7,31,97):
            a,b,_=trial(values,B);c,d,_=tree(values,B)
            self.assertEqual(a,c);self.assertEqual(b,d)
    def test_comparison(self):
        result=compare(1009*1901,31,200)
        self.assertTrue(result['outputs_exactly_equal'])
        self.assertEqual(result['independent']['smooth'],result['batch_tree']['smooth'])
    def test_invalid(self):
        with self.assertRaises(ValueError):tree([],31)
        with self.assertRaises(ValueError):tree([0,2],31)


if __name__=='__main__':unittest.main()
