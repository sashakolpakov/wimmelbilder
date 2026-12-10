import random
import unittest
from polynomial_block_factor import Ring, make_tree, evaluate, search


class PolynomialBlocksTest(unittest.TestCase):
    def test_multipoint_against_horner(self):
        rng=random.Random(12)
        for n in (15, 77, 143):
            for count in range(1,9):
                points=[rng.randrange(n) for _ in range(count)]
                coefficients=[rng.randrange(n) for _ in range(8)]
                ring=Ring(n)
                got=evaluate(ring,coefficients,make_tree(ring,points))
                expected=[]
                for x in points:
                    y=0
                    for a in reversed(coefficients): y=(y*x+a)%n
                    expected.append(y)
                self.assertEqual(got,expected)

    def test_find_and_verify(self):
        for n in (15,30,77,121,143,101*113,1009*1013):
            for width in (2,5,11):
                result=search(n,width)
                self.assertTrue(result['verified'], (n,width,result))
        self.assertIsNone(search(101,4)['factor'])

    def test_collision(self):
        result=search(15,4)
        self.assertGreater(result['replay_checks'],0)
        self.assertTrue(result['verified'])


if __name__ == '__main__':
    unittest.main()
