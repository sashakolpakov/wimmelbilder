import unittest
from correlation_dimensions import shifted, oracle_shifted, independent_direct


class CorrelationDimensionsTest(unittest.TestCase):
    def test_shifted(self):
        for p,q in ((3,5),(11,13)):
            for d in range(1,8):
                self.assertEqual(shifted(p*q,d)['count'],oracle_shifted(p,q,d))
    def test_independent_grid(self):
        base=shifted(15,2)['count']
        self.assertEqual(independent_direct(15,2)['count'],base**2)
        with self.assertRaises(ValueError):
            independent_direct(101,3)


if __name__ == '__main__':
    unittest.main()
