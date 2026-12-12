"""Verify the displayed examples and every allowed symbol matrix on up to four pairs."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt
import json


def rank_mod_two(rows):
    pivots = {}
    for row in rows:
        word = sum(bit << j for j, bit in enumerate(row))
        while word:
            top = word.bit_length() - 1
            if top not in pivots:
                pivots[top] = word
                break
            word ^= pivots[top]
    return len(pivots)


def monsky_matrices(pairs, choices):
    n = 2 * pairs
    symbol = [[0] * n for _ in range(n)]
    bits = iter(choices)

    def set_pair(i, j, value):
        symbol[i][j] = value
        symbol[j][i] = 1 - value

    for i in range(pairs):
        set_pair(2*i, 2*i+1, next(bits))
        for j in range(i+1, pairs):
            for col in (2*j, 2*j+1):
                value = next(bits)
                for row in (2*i, 2*i+1):
                    set_pair(row, col, value)
    for i in range(n):
        symbol[i][i] = 1 ^ (sum(symbol[i]) % 2)
    identity = [[int(i == j) for j in range(n)] for i in range(n)]
    upper = [identity[i] + symbol[i] for i in range(n)]
    even = upper + [list(col) + identity[i] for i, col in enumerate(zip(*symbol))]
    odd = upper + [[value ^ int(i == j) for j, value in enumerate(row)] + identity[i]
                   for i, row in enumerate(symbol)]
    return odd, even


def double(point):
    x, y = point
    assert y*y == x**3 - 36*x and y
    slope = (3*x*x - 36)/(2*y)
    xx = slope*slope - 2*x
    return xx, slope*(x-xx)-y


def check():
    counts = []
    for k in range(1, 5):
        number = 0
        for bit_tuple in product((0, 1), repeat=k*k):
            odd, even = monsky_matrices(k, bit_tuple)
            assert rank_mod_two(odd) == rank_mod_two(even) == 4*k
            number += 1
        counts.append(number)

    for p in (3, 11):
        assert pow(5561, (p-1)//2, p) == p-1
    for p in (67, 83):
        assert pow(33, (p-1)//2, p) == 1
    P = (Fraction(12), Fraction(36))
    P2, P4 = double(P), double(double(P))
    rows = []
    roots = []
    for x, _ in (P2, P4):
        row = [(x+d)*Fraction(140**2, 3) for d in (-6, 0, 6)]
        rad = []
        for value in row:
            integer = value*3
            assert integer.denominator == 1
            u = isqrt(integer.numerator)
            assert u*u == integer
            rad.append(u)
        assert row[1]-row[0] == row[2]-row[1] == 2*140**2
        rows.append(row)
        roots.append(rad)
    N = 11*23*37*47
    assert all(b-a == N for a, b in zip(*rows))
    assert roots == [[70, 350, 490], [1151, 1201, 1249]]
    assert 81933**2 % N == 3 and all(gcd(x,N) == 1 for r in roots for x in r)
    residues = [(x*x*pow(3,-1,N)) % N for x in roots[0]]
    return dict(pairs_tested=list(range(1,5)), patterns_with_both_matrices_full_rank=counts,
                positive_rectangle_numerators_before_squaring=roots,
                positive_rectangle_common_denominator=3, vertical_difference=N,
                horizontal_step=2*140**2, native_square_residues=residues)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
