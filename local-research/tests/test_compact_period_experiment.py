import unittest
from compact_period_experiment import test as check, correlation_direct, correlation_oracle, recover_from_c1


class CompactPeriodTest(unittest.TestCase):
    def test_examples(self):
        result = check(101 * 113, [30, 101, 113, 11413])
        self.assertEqual([x['nontrivial_factor'] for x in result['results']], [None, 101, 113, None])
    def test_invalid(self):
        with self.assertRaises(ValueError):
            check(15, [0])

    def test_exact_correlation_and_recovery(self):
        n = 11 * 13
        for shift in (0, 1, 11, 13, 143):
            self.assertEqual(correlation_direct(n, shift)[0], correlation_oracle(11, 13, shift))
        self.assertEqual(recover_from_c1(n, correlation_direct(n, 1)[0]), [11, 13])
        self.assertIsNone(recover_from_c1(n, n + 4))


if __name__ == '__main__':
    unittest.main()
