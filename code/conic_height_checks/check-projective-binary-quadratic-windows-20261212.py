"""Exact coefficient-lattice and finite primitive-root check; requires sympy and python-flint."""
from fractions import Fraction
from hashlib import sha256
from math import comb, gcd
from pathlib import Path
import json

from flint import fmpz_mat
import sympy as sp


def check_region(modulus, square, rho, width, vmax, k):
    d = 2 * k
    s, t = rho.numerator, rho.denominator
    scale = t**d
    rows, translated = [], []
    for j in range(d + 1):
        h = j // 2
        row = [0] * (d + 1)
        for i in range(h + 1):
            row[2 * i + j % 2] = modulus**(k - h) * comb(h, i) * (-square)**(h - i)
        rows.append(row)
        translated.append([
            sum(row[i] * comb(i, b) * s**(i - b) * t**(d - i + b)
                for i in range(b, d + 1)) * width**b * vmax**(d - b)
            for b in range(d + 1)
        ])
    matrix = fmpz_mat(translated)
    reduced, transform = matrix.lll(transform=True, gram='exact')
    assert reduced == transform * matrix
    actual_det = abs(int(matrix.det()))
    expected_det = scale**(d + 1) * modulus**(k * (k + 1)) * (width * vmax)**(k * (d + 1))
    assert actual_det == expected_det
    norms = sum(int(reduced[0, b])**2 for b in range(d + 1))
    assert (d + 1) * norms < (scale * modulus**k)**2
    coeffs = [sum(int(transform[0, j]) * rows[j][b] for j in range(d + 1)) for b in range(d + 1)]
    poly = sp.Poly.from_list(coeffs[::-1], sp.symbols('X'))
    candidates = set()
    def valid(m, n):
        return 0 < n <= vmax and abs(m - rho * n) <= width and (m*m - square*n*n) % modulus == 0
    for fac, _ in sp.factor_list(poly)[1]:
        if fac.degree() != 1:
            continue
        root = Fraction(-int(fac.nth(0)), int(fac.nth(1)))
        if valid(root.numerator, root.denominator):
            candidates.add((root.numerator, root.denominator))
    brute = set()
    for n in range(1, vmax + 1):
        center = rho * n
        for m in range(center.__floor__() - width, center.__ceil__() + width + 1):
            if gcd(m, n) == 1 and valid(m, n):
                brute.add((m, n))
    assert candidates == brute
    return {'modulus': modulus, 'square': square, 'slope': str(rho), 'width': width,
            'denominator_bound': vmax, 'k': k, 'integer_rescaling': scale,
            'determinant_verified': True, 'squared_scaled_norm': norms,
            'squared_vanishing_threshold': (scale * modulus**k)**2,
            'primitive_directions': sorted(candidates)}


if __name__ == '__main__':
    p, q = 1009, 1013
    n = p * q
    reference = 7 * pow(5, -1, n) % n
    record = check_region(n, reference**2 % n, Fraction(5, 9), 6, 8, 5)
    other = (reference + p * ((-2 * reference) * pow(p, -1, q) % q)) % n
    assert other**2 % n == record['square']
    record['comparison'] = {'reference': reference, 'planted_other': other, 'gcd': gcd(other-reference,n)}
    assert record['comparison']['gcd'] == p
    result = json.dumps(record, indent=2, sort_keys=True) + '\n'
    print(result, end='')
