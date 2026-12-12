"""Independent literal enumeration for the predeclared product-noise controls."""
from fractions import Fraction
from itertools import product
from math import gcd
import json


def text_fraction(x):
    return f"{x.numerator}/{x.denominator}"


def nearest_integer(x):
    y = x + Fraction(1, 2)
    return y.numerator // y.denominator


def prefix(values):
    out = [0]
    for x in values:
        out.append(out[-1] + x)
    return out


def fixture(p, q, xy):
    n = p * q
    e = q * pow(q, -1, p) % n

    def center(a, b):
        return (e * a + (1 - e) * b) % n

    def counts(a, b):
        c = center(a, b)
        return [xy[(z - c) % n] for z in range(n)]

    corners = [(1, 0), (0, 1), (1, 1), (0, 0)]
    rows = [counts(a, b) for a, b in corners]
    prefixes = [prefix(row) for row in rows]
    maximum = Fraction(0)
    for (a, b), row, pref in zip(corners, rows, prefixes):
        for z, ct in enumerate(row):
            direct = Fraction(ct, n * n)
            predicted = ((1 - Fraction(1, p) + int((z-a) % p == 0))
                         * (1 - Fraction(1, q) + int((z-b) % q == 0)))
            assert n * direct == predicted
            ticket_sum = sum((int(t % p != 0) + int((z-a) % p == 0))
                             * (int(t % q != 0) + int((z-b) % q == 0))
                             for t in range(n))
            assert Fraction(ticket_sum, n) == predicted
        for a0 in range(n + 1):
            for b0 in range(a0, n + 1):
                discrepancy = abs(Fraction(pref[b0] - pref[a0], n*n)
                                  - Fraction(b0-a0, n))
                maximum = max(maximum, discrepancy)
                assert discrepancy <= Fraction(3, n)

    signs = (1, 1, -1, -1)
    mixed = (center(1, 0), center(0, 1))
    assert all(x not in (0, 1) for x in mixed) and mixed[0] != mixed[1]
    bits = (16*n - 1).bit_length()
    error = Fraction(1, 1 << bits)
    assert error <= Fraction(1, 16*n)
    exact_counts = []
    for endpoint in range(n + 1):
        combined = Fraction(sum(s * pref[endpoint]
                                for s, pref in zip(signs, prefixes)), n)
        expected = sum(x < endpoint for x in mixed) - int(1 < endpoint) - int(0 < endpoint)
        assert combined == expected
        exact_counts.append(int(combined) + int(1 < endpoint) + int(0 < endpoint))
        for errors in product((-1, 1), repeat=4):
            observed = combined + n * error * sum(s*d for s, d in zip(signs, errors))
            assert nearest_integer(observed) == expected
    lo, hi = 0, n
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if exact_counts[mid] > 0:
            hi = mid
        else:
            lo = mid
    found = hi - 1
    assert found == min(mixed)
    factor = gcd(found, n)
    assert 1 < factor < n and n % factor == 0

    for r in (2, n-1):
        assert gcd(r, n) == 1
        other = [(0, 3*r), (r, 4*r), (0, 4*r), (r, 3*r)]
        other_prefixes = [prefix(counts(a, b)) for a, b in other]
        centers = [center(a, b) for a, b in other]
        assert len(set(centers)) == 4
        for endpoint in range(n+1):
            combined = Fraction(sum(s*pref[endpoint]
                                    for s, pref in zip(signs, other_prefixes)), n)
            expected = sum(s*int(c < endpoint) for s, c in zip(signs, centers))
            assert combined == expected

    return {
        'n': n, 'ordered_primes': [p, q], 'idempotents': list(mixed),
        'recovered_factor': factor, 'maximum_interval_discrepancy': text_fraction(maximum),
        'interval_bound': text_fraction(Fraction(3, n)),
        'oracle_error': text_fraction(error),
        'point_density_checks': 4*n, 'ticket_terms': 4*n*n,
        'interval_checks': 4*(n+1)*(n+2)//2,
        'calibrating_prefix_checks': n+1, 'oracle_error_cases': 16*(n+1),
        'disjoint_rectangle_prefix_checks': 2*(n+1),
    }


def main():
    rows = []
    xy_pairs = 0
    for p, q in [(3, 5), (5, 7), (7, 11)]:
        n = p*q
        xy = [0]*n
        for x, y in product(range(n), repeat=2):
            xy[x*y % n] += 1
            xy_pairs += 1
        assert sum(xy) == n*n
        rows.extend([fixture(p, q, xy), fixture(q, p, xy)])
    keys = ['point_density_checks', 'ticket_terms', 'interval_checks',
            'calibrating_prefix_checks', 'oracle_error_cases',
            'disjoint_rectangle_prefix_checks']
    out = {'status': 'PASS', 'literal_product_pairs': xy_pairs,
           'totals': {key: sum(r[key] for r in rows) for key in keys},
           'fixtures': rows}
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
