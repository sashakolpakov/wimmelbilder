import unittest
from period_outcome_law import audit
from distributed_gcd_sampling import prime


class PeriodOutcomeTests(unittest.TestCase):
    def test_exact_finite_crt_counts(self):
        for p,q in ((3,5),(5,7),(11,13),(17,19)):
            for b in (2,3,5,10,20):
                result=audit(p,q,b)
                self.assertTrue(result['matches'])
                self.assertEqual(sum(result['observed'].values()),(p-1)*(q-1))

    def test_exhaustive_small_prime_pairs(self):
        primes=[p for p in range(3,60,2) if prime(p)]
        for i,p in enumerate(primes):
            for q in primes[i+1:]:
                for bound in (2,3,5,10,20,30):
                    self.assertTrue(audit(p,q,bound)['matches'],(p,q,bound))


if __name__=='__main__':unittest.main()
