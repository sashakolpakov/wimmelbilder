"""Fixed toy checks of dense unit resultants and the exact trace decoder."""
import json
from math import gcd


def jacobi(a, n):
    sign = 1
    a %= n
    while a:
        while not a & 1:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        a, n = n, a
        if a % 4 == n % 4 == 3:
            sign = -sign
        a %= n
    return sign if n == 1 else 0


def determinant(matrix):
    a = [row[:] for row in matrix]
    sign, previous = 1, 1
    for k in range(len(a) - 1):
        pivot = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                numerator = a[k][k] * a[i][j] - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = a[k][k]
    return sign * a[-1][-1]


def square_polynomial(n, u):
    coefficients = [0] * n
    for y in range(n):
        coefficients[u * y * y % n] += 1
    return coefficients


def cyclic_determinant(coefficients):
    n = len(coefficients)
    return determinant([[coefficients[(i - j) % n] for j in range(n)]
                        for i in range(n)])


def decode_power_of_nine(value, bits):
    exponent = 0
    for j in range(bits - 3):
        modulus = 1 << (j + 4)
        residual = value * pow(pow(9, exponent, modulus), -1, modulus) % modulus
        if residual != 1:
            assert residual == pow(9, 1 << j, modulus)
            exponent += 1 << j
    assert pow(9, exponent, 1 << bits) == value
    return exponent


cases = []
for n in (9, 15, 21, 35):
    p1 = square_polynomial(n, 1)
    d0 = cyclic_determinant(p1)
    assert d0 > 0 and d0 % 2
    bits = (n - 1).bit_length() + 3
    modulus = 1 << bits
    count = 0
    for u in range(1, n):
        if gcd(u, n) != 1:
            continue
        pu = square_polynomial(n, u)
        dm = cyclic_determinant([a - 2 * b for a, b in zip(p1, pu)])
        value = -dm * pow(d0, -1, modulus) % modulus
        exponent = decode_power_of_nine(value, bits)
        signs = [jacobi(u, n // gcd(k, n)) for k in range(n)]
        assert signs[0] == 1 and signs.count(-1) % 2 == 0
        assert exponent == signs.count(-1) // 2
        assert n - 4 * exponent == sum(signs)
        assert -dm == d0 * pow(9, exponent)
        count += 1
    cases.append({'modulus': n, 'unit_cases': count, 'precision_bits': bits})
print(json.dumps({'cases': cases, 'total_exact_cases': sum(c['unit_cases'] for c in cases),
                  'scope': 'Dense integer determinants on fixed toy moduli; no target-cost evaluator is tested.',
                  'all_passed': True}, indent=2))
