import unittest
from relation_study.lattice_qs import scan
from relation_study.batch_smooth import trial


class LatticeQSTests(unittest.TestCase):
    def test_subset_and_accounting(self):
        n=1009*1901
        full=scan(n,31,2000,False)
        sub=scan(n,31,2000,True)
        self.assertEqual(full['exit'],'completed')
        self.assertEqual(sub['exit'],'completed')
        self.assertEqual(full['candidates_tested'],2000)
        self.assertLessEqual(sub['candidates_tested'],full['candidates_tested'])
        self.assertLessEqual(sub['smooth_values'],full['smooth_values'])
        self.assertEqual(len(sub['chosen_moduli']),2)
        lo,hi=sub['search_interval']
        actual=[x for x in range(lo,hi) if all((x*x-n)%p==0 for p in sub['chosen_moduli'])]
        self.assertEqual(len(actual),sub['candidates_tested'])
        _,_,expected=trial([x*x-n for x in actual],31)
        self.assertEqual(expected['smooth'],sub['smooth_values'])
    def test_small_factor_exit(self):
        r=scan(3*101,31,100,True)
        self.assertEqual(r['exit'],'small_factor')
        self.assertEqual(303%r['factor'],0)
    def test_invalid(self):
        with self.assertRaises(ValueError):scan(100,31)


if __name__=='__main__':unittest.main()
