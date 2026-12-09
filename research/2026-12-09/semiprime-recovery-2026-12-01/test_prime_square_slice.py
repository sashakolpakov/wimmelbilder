"""Exact finite regression checks for both square-slice charts and the proposal."""

from collections import Counter
from math import gcd, isqrt
from random import Random
import unittest

import dyadic_square_slice as dyadic
import prime_square_slice as prime


def small_prime(n):
    """Exact trial division, used only on the small test denominators."""
    return n >= 2 and all(n % i for i in range(2, isqrt(n) + 1))


def direct(n, start, width, dilation, height, multiplier, reduced):
    inverse = pow(dilation, -1, n)
    return [w for w in range(height)
            if (not reduced or w % dilation) and
            (multiplier * (w * inverse)**2 - start) % n < width]


class SliceChecks(unittest.TestCase):
    def test_local_roots(self):
        rng = Random(31)
        for bits in range(10):
            modulus = 1 << bits
            for r in range(modulus):
                expected = [w for w in range(modulus) if w * w % modulus == r]
                prog = dyadic.square_progressions(r, bits)
                got = sorted(w for first, step in prog for w in range(first, modulus, step))
                self.assertEqual(got, expected)
        for p in (3, 5, 7, 13, 17, 41):
            modulus = p * p
            roots = [[] for _ in range(modulus)]
            for w in range(modulus):
                if w % p:
                    roots[w*w % modulus].append(w)
            for r, expected in enumerate(roots):
                self.assertEqual(prime._unit_square_progressions(r, p, rng.randrange),
                                 tuple((w, modulus) for w in expected))

    def test_windows_and_rank(self):
        rng = Random(73)
        cases = ranks = 0
        for n in (9, 15, 35, 77):
            starts = range(n) if n <= 15 else (-2*n-1, 0, n//2, n-1, 3*n+1)
            widths = range(1, n + 1) if n <= 15 else (1, 2, isqrt(n), n-1, n)
            heights = (isqrt(n),) if n <= 15 else (0, 1, isqrt(n), n)
            for d in (1, 2, 4, 3, 5, 7, 13):
                if gcd(d, n) != 1:
                    continue
                reduced = d > 1 and d % 2 == 1
                if reduced:
                    runs, count, select = (prime.prime_slice_runs, prime.prime_slice_count,
                                           prime.prime_slice_select)
                    kwargs = {"is_prime": small_prime, "draw": rng.randrange}
                else:
                    runs, count, select = dyadic.slice_runs, dyadic.slice_count, dyadic.slice_select
                    kwargs = {}
                for a in (-3, -2, 1, 2, 3):
                    if gcd(a, n*d) != 1 or (not reduced and a % 2 == 0):
                        continue
                    for x in starts:
                        for b in widths:
                            for h in heights:
                                args = (n, x, b, d, h, a)
                                expected = direct(*args, reduced=reduced)
                                ws = [first + i*step for first, step, length in runs(*args, **kwargs)
                                      for i in range(length)]
                                self.assertEqual(sorted(ws), expected, args)
                                self.assertEqual(count(*args, **kwargs), len(expected), args)
                                for i, w in enumerate(ws):
                                    self.assertEqual(select(i, *args, **kwargs),
                                                     w*pow(d, -1, n) % n, args)
                                with self.assertRaises(IndexError):
                                    select(len(ws), *args, **kwargs)
                                cases += 1
                                ranks += len(ws)
        print(f"Verified {cases} chart windows, {ranks} valid ranks and every end rank.")

    def test_one_proposal(self):
        rng = Random(97)
        slots = accepted = 0
        for n, x, b, h, lo, hi, a in (
            (77, -3, 7, 8, 2, 15, 1),
            (77, 71, 17, 13, 3, 17, -2),
            (35, 1, 35, 35, 2, 15, 3),
            (221, 891, 11, 14, 7, 13, -3),
            (35, 0, 1, 1, 2, 8, 1),
        ):
            cap = prime.proposal_rank_cap(n, b, h, a, lo, hi)
            outputs = Counter()
            expected = set()
            for d in range(lo, hi + 1):
                if d % 2 and small_prime(d) and gcd(d, a*n) == 1:
                    expected.update((d, w*pow(d, -1, n) % n)
                                    for w in direct(n, x, b, d, h, a, reduced=True))
                for rank in range(cap):
                    choices = iter((d-lo, rank))

                    def draw(bound):
                        value = next(choices, None)
                        if value is None:
                            return rng.randrange(bound)  # Tonelli–Shanks, if used
                        self.assertLess(value, bound)
                        return value

                    pair = prime.prime_slice_proposal(n, x, b, h, lo, hi, a,
                                                      is_prime=small_prime, draw=draw)
                    if pair is not None:
                        outputs[pair] += 1
                    slots += 1
            self.assertEqual(outputs, Counter(expected))
            accepted += sum(outputs.values())
        print(f"Verified {slots} proposal slots and {accepted} equiprobable accepted pairs.")

    def test_boundaries(self):
        for d, a in ((2, 1), (9, 1), (7, 1), (3, -3), (3, 7)):
            with self.assertRaises(ValueError):
                prime.prime_slice_count(77, 5, 3, d, 9, a, is_prime=small_prime)
        with self.assertRaises(IndexError):
            prime.prime_slice_select(-1, 77, 5, 3, 13, 8, is_prime=small_prime)
        self.assertIsNone(prime.prime_slice_proposal(77, 0, 5, 0, 3, 7, is_prime=small_prime))
        with self.assertRaises(ValueError):
            prime.proposal_rank_cap(77, 78, 2, 1, 3, 17)
        with self.assertRaises(ValueError):
            prime.proposal_rank_cap(77, 5, 2, 1, 17, 3)


if __name__ == "__main__":
    unittest.main()
