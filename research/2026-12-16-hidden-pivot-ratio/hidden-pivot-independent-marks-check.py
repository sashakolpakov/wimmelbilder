"""Exhaustive two-edge lower numerators, before the common one-row reserve constant."""
from fractions import Fraction
from math import comb
import json
from pathlib import Path
import numpy as np


def dyadic_depth(p, u):
    folded = 2 * min(u, p - u)
    return (p - 1).bit_length() if not folded else max(0, ((p - 1) // folded).bit_length())


def census(p):
    n = p - 1
    units = np.arange(1, p, dtype=np.int64)
    ranks = np.array([0] + [dyadic_depth(p, u) for u in units.tolist()], dtype=np.int64)
    # Array indexed by collision spacing r and normalized hidden slope q.
    r = units[1:, None]
    phases = (r * units) % p
    a = ranks[units]
    c = ranks[phases]
    bits = 4 * int(ranks.max())
    mass_unit = 1 << bits

    def cost(first, second):
        # Ceiling makes the dyadic reserve rational on every cell.
        return np.maximum(0, 4 * first - second + 1) // 2

    left_cost = cost(a, c)
    other_left = cost(c, a)
    ordinary_total = 0
    amplified_total = 0
    improved = 0
    for d in units.tolist():
        b = ranks[d * units % p]
        e = ranks[d * phases % p]
        ordinary = np.left_shift(1, bits - 2 * (a + b))
        ordinary = ordinary + np.left_shift(1, bits - 2 * (c + e))
        enhanced = np.left_shift(1, bits - left_cost - cost(b, e))
        enhanced += np.left_shift(1, bits - other_left - cost(e, b))
        lo = ordinary.min(axis=1)
        hi = enhanced.min(axis=1)
        assert (hi >= lo).all()
        ordinary_total += sum(lo.tolist())
        amplified_total += sum(hi.tolist())
        improved += int(np.count_nonzero(hi > lo))
    presentations = Fraction(n * (n - 2) * (n - 3), 2 * comb(n, 3) ** 2)
    cells = n * (n - 1)
    outputs = {}
    for label, total in [('ordinary', ordinary_total), ('amplified', amplified_total)]:
        average = Fraction(total, cells * mass_unit)
        contribution = presentations * Fraction(total, mass_unit)
        outputs[label] = {'mean_minimum_numerator': str(average),
                          'two_edge_contribution_before_reserve_constant_squared': str(contribution),
                          'n_squared_times_contribution': float(n**2 * contribution)}
    return {'prime': p, 'ordered_d_spacing_cells': cells, 'improved_cells': improved,
            'amplification_ratio': amplified_total / ordinary_total, **outputs}


if __name__ == '__main__':
    report = {'model': 'Shared half-grid homogeneous folded rank, unscaled rational lower numerators, two edges for the printed ratio. Exact arbitrary-precision totals.',
              'arms': [census(p) for p in (67, 127, 257, 509)]}
    destination = Path(__file__).with_name('hidden-pivot-independent-marks-check.json')
    destination.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps([(row['prime'], row['improved_cells'], row['amplification_ratio'])
                      for row in report['arms']]))
