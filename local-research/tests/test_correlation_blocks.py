import random
import unittest
from correlation_blocks import direct_block, oracle_block, oracle_block_inclusion


class CorrelationBlocksTest(unittest.TestCase):
    def test_intervals_offsets_and_repeated_residues(self):
        rng = random.Random(42)
        for p,q in ((3,5),(5,7),(11,13)):
            for _ in range(50):
                start = rng.randrange(0, p*q*3)
                stop = start + rng.randrange(0,p*q*2)
                offsets = tuple(rng.randrange(-20,21) for _ in range(rng.randrange(1,6)))
                direct = direct_block(p*q,start,stop,offsets)['count']
                self.assertEqual(direct, oracle_block(p,q,start,stop,offsets)['count'])
                self.assertEqual(direct, oracle_block_inclusion(p,q,start,stop,offsets)['count'])
    def test_additivity(self):
        for offsets in ((0,1),(0,1,2,7)):
            whole=oracle_block_inclusion(11,13,9,333,offsets)['count']
            parts=sum(oracle_block_inclusion(11,13,a,b,offsets)['count'] for a,b in ((9,30),(30,99),(99,333)))
            self.assertEqual(whole,parts)


if __name__ == '__main__':
    unittest.main()
