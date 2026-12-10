import math
import unittest
from correlation_sampling_search import sample_factor, theoretical_probability


class SamplingFactorTests(unittest.TestCase):
    def test_exact_probability(self):
        for p,q in ((3,5),(5,7),(11,13)):
            n=p*q
            good=sum(any(1<math.gcd(y,n)<n for y in (x,x+1)) for x in range(n))
            self.assertAlmostEqual(good/n,theoretical_probability(p,q))
    def test_public_search_and_cap(self):
        out=sample_factor(11*13,42,1000)
        self.assertIn(out['factor'],(11,13))
        result=sample_factor(101,2,100)
        self.assertIsNone(result['factor'])
        self.assertEqual(result['samples'],100)
    def test_repeatable(self):
        a=sample_factor(11*13,1,100)
        b=sample_factor(11*13,1,100)
        a.pop('seconds'); b.pop('seconds')
        self.assertEqual(a,b)


if __name__=='__main__': unittest.main()
