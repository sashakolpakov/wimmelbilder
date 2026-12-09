import unittest
from collections import Counter
from itertools import product

from flint import acb, arb, ctx, fmpq

from geometric_square_window_projection import geometric_projection


def direct_labels(n, width, d, side, order, arm):
    arms = (1, -1) if arm is None else (arm,)
    sites = Counter()
    for digits in product(range(side), repeat=order):
        z = (1 + 2 * sum(digits)) * pow(d, -1, n) % n
        for a in arms:
            sites[a * z**2 % n] += 1
    return [fmpq(n * sum(sites[(x + b) % n] for b in range(width)),
                 len(arms) * side**order) for x in range(n)]


class GeometricProjectionTests(unittest.TestCase):
    def test_against_all_shifts(self):
        checks = 0
        for n, d, side, order in ((9, 1, 1, 3), (35, 2, 3, 3), (77, 4, 4, 3),
                                  (143, 8, 5, 4)):
            D = d*d
            for width in (1, n // 3, n - 1):
                for arm in (1, -1, None):
                    labels = direct_labels(n, width, d, side, order, arm)
                    for level in (1 << i for i in range(d.bit_length())):
                        for m in range(level):
                            ticks = (-1, 0, 1, D - 1, D, D + 1, (n*D)//3, n*D + 2)
                            for t in ticks:
                                score = geometric_projection(n, t, width, d, level, m, side,
                                                             order, multiplier=arm, bits=70)
                                with ctx.workprec(300):
                                    reference = sum(
                                        acb(fmpq(2 * j * m, level)).exp_pi_i()
                                        * labels[((t + j * (n*D//level) + D - 1)//D) % n]
                                        for j in range(level)
                                    ) / level
                                    self.assertTrue(score.overlaps(reference),
                                                    (n, t, width, d, level, m, side, order, arm))
                                    self.assertLessEqual(score.rad().upper(), arb(2)**-70)
                                checks += 1
        self.assertEqual(checks, 72 * (1 + 3 + 7 + 15))

    def test_compressed_level(self):
        # At 2^46 shifts the entire window contribution is on sheet k=D-1.
        # Its congruence (1+2W)^2=1 mod E consists of four W classes mod E/2.
        d = 1 << 46
        D = d*d
        n = D**2 + 1
        t = (D - 1)*n
        side, width, order = D//8, D//2, 2

        def project(level, m):
            value = geometric_projection(n, t, width, d, level, m, side, order, bits=100)
            self.assertLessEqual(value.rad().upper(), arb(2)**-100)
            return value

        # Conversion of the large rational reference also needs >185 mantissa bits.
        with ctx.workprec(300):
            dc = project(d, 0)
            self.assertTrue(dc.contains(fmpq(8 * n, D)))
            self.assertTrue(project(d//2, 1).overlaps(project(d, 1) + project(d, 1 + d//2)))

    def test_domain(self):
        samples = ((77, 0, 2, 4, 8, 1, 3, 2), (77, 0, 2, 4, 3, 1, 3, 2),
                   (77, 0, 2, 3, 1, 0, 3, 2), (9, 0, 2, 1, 1, 0, 3, 2))
        for args in samples:
            with self.assertRaises(ValueError):
                geometric_projection(*args)


if __name__ == "__main__":
    unittest.main()
