"""Blind determinant-pencil test on four elliptic abscissa pairs."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, gcd, isqrt
from pathlib import Path
from time import process_time

from flint import fmpz_mat, fmpz_poly


RADICANDS = (2, 3, 5, 7)
PARTS = ((0, 1), (0, 2), (0, 3))
POWERS = (11, 19, 31)


def tensor_power(modulus, center, weights, exponent):
    coeffs = [1] + [0] * 15
    for _ in range(exponent):
        step = [center * x for x in coeffs]
        for i, (weight, d) in enumerate(zip(weights, RADICANDS)):
            bit = 1 << i
            for mask, x in enumerate(coeffs):
                step[mask ^ bit] += weight * x * (d if mask & bit else 1)
        coeffs = [x % modulus for x in step]
    return coeffs


def masks(pair):
    a, b = (1 << i for i in pair)
    return (0, a, b, a | b)


def flatten(values, pair):
    other = tuple(i for i in range(4) if i not in pair)
    return fmpz_mat([[values[i | j] for j in masks(other)] for i in masks(pair)])


def pencil(modulus, left, right, pair):
    a, b = flatten(left, pair), flatten(right, pair)
    values = [int((a + k*b).det()) % modulus for k in range(5)]
    result, falling = fmpz_poly([]), fmpz_poly([1])
    for k in range(5):
        result += falling * ((values[0] * pow(factorial(k), -1, modulus)) % modulus)
        values = [(y-x) % modulus for x,y in zip(values, values[1:])]
        falling *= fmpz_poly([-k, 1])
    result = fmpz_poly([int(v) % modulus for v in result.coeffs()])
    assert (result(-1) - (a-b).det()) % modulus == 0
    assert (result[4] - b.det()) % modulus == 0
    return result


def solve(name, n):
    started = process_time()
    g = gcd(n, 2*3*5*7)
    result = dict(id=name, n=str(n), guard=str(g), tests=0, proper=[], global_zero=[])
    def inspect(value, probe, m, parts):
        d = gcd(n, int(value))
        result['tests'] += 1
        if d == n:
            result['global_zero'].append([probe, m, parts])
        elif d > 1:
            assert n % d == 0
            result['proper'].append(dict(probe=probe, m=m, parts=parts,
                                         factor=str(d), cofactor=str(n//d)))
    if g == 1:
        center = isqrt(n)
        for m in POWERS:
            a = tensor_power(n, center, (1, 1, 1, 1), m)
            b = tensor_power(n, center + 1, (1, 2, 3, 5), m+3)
            polynomials = [pencil(n, a, b, pair) for pair in PARTS]
            for j, f in enumerate(polynomials):
                for k in (0, 1, -1):
                    inspect(f(k), 'base'+str(k), m, [j])
                inspect(f[4], 'infinity', m, [j])
                # The homogeneous quartic discriminant stays defined at a lost leading term.
                if f[4]:
                    disc = f.discriminant()
                elif f.degree() == 3:
                    disc = f[3]**2 * f.discriminant()
                else:
                    disc = 0
                inspect(disc, 'discriminant', m, [j])
            for i, j in combinations(range(3), 2):
                f, h = polynomials[i], polynomials[j]
                # A fixed 8 by 8 Sylvester matrix includes a possible common infinity.
                rows = []
                for term in (f,h):
                    for shift in range(4):
                        rows.append([term[k-shift] if 0 <= k-shift <= 4 else 0 for k in range(8)])
                inspect(fmpz_mat(rows).det(), 'resultant', m, [i,j])
    result['cpu_s'] = round(process_time()-started, 6)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('panel', type=Path)
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    rows = [solve(label, int(n)) for label,n in
            (line.split() for line in args.panel.read_text().splitlines())]
    receipt = dict(input_sha256=sha256(args.panel.read_bytes()).hexdigest(), rows=rows)
    with args.out.open('x') as dest:
        json.dump(receipt, dest)
        dest.write('\n')
