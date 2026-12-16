"""Pure arithmetic API for the original and doubled points on a compiled CM cycle.

compile_traces reads no files. The caller supplies only the decimal n and the
three public coefficient arrays, in increasing degree: H, neighbour sum S
and neighbour product P. Returned polynomial values are python-flint objects.
"""
from hashlib import sha256
from math import gcd
import json

from flint import fmpz_mod_poly_ctx, fmpz_poly


class NonunitGuard(ArithmeticError):
    def __init__(self, name, divisor):
        self.name = name
        self.divisor = divisor
        super().__init__(f"{name} has gcd {divisor}")


def trace_digest(values, h):
    table = [[str(int(poly[k])) for k in range(h)] for poly in values]
    return sha256(json.dumps(table, separators=(",", ":")).encode()).hexdigest()


def compile_traces(n, hilbert_coeffs, neighbor_sum_coeffs, neighbor_product_coeffs):
    n = int(n)
    R = fmpz_mod_poly_ctx(n)
    H, S, P = [R(list(map(int, coeffs))) for coeffs in
               (hilbert_coeffs, neighbor_sum_coeffs, neighbor_product_coeffs)]
    h = H.degree()
    if h not in (11, 17) or H[h] != 1 or max(S.degree(), P.degree()) >= h:
        raise ValueError("expected a monic pilot polynomial and two reduced coefficients")
    x, zero, one = R.gen(), R(0), R(1)
    integral_H = fmpz_poly(list(map(int, H)))
    guards = {}

    def guard(name, value):
        g = gcd(n, int(value))
        guards[name] = g
        if g != 1:
            raise NonunitGuard(name, g)

    guard("six", 6)
    guard("Hilbert discriminant", integral_H.resultant(integral_H.derivative()))
    guard("j", H(0))
    guard("j-1728", H(1728))

    def mul(a, b):
        return a.mul_mod(b, H)

    def evaluate_at(poly, a, b):
        u, v = zero, zero
        for coefficient in reversed(list(poly)):
            cross = mul(v, b)
            u, v = (mul(u, a) - mul(cross, P) + int(coefficient),
                    mul(u, b) + mul(v, a) + mul(cross, S))
        return u, v

    assert evaluate_at(H, zero, one) == (zero, zero)
    c2 = -x*x + 1488*x - 162000
    assert P - mul(c2+S, S) == 1488*x*x + 40773375*x + 8748000000
    assert mul(c2+S, P) == x**3 - 162000*x*x + 8748000000*x - 157464000000000
    points = [(x, zero), (zero, one)]
    for a in range(1, h + 1):
        u, v = evaluate_at(S, *points[a])
        old_u, old_v = points[a - 1]
        points.append((u - old_u, v - old_v))
    assert points[h:h+2] == points[:2]

    quotient, remainder = divmod(H, x - 1728)
    reciprocal = -pow(int(remainder[0]), -1, n) * quotient
    assert mul(x - 1728, reciprocal) == one
    k = mul(x, reciprocal)
    f = 8 - 8*k
    xp, yp = 2*f, mul(f, f)
    a_twist, b_twist = -3*mul(k, yp), -2*mul(k, mul(yp, f))
    image = 4 + 14*k + (9*pow(4, -1, n))*mul(k, k)
    xp2, yp2 = mul(xp, xp), mul(yp, yp)
    numerator = 3*xp2 + a_twist
    assert yp2 == mul(xp2, xp) + mul(a_twist, xp) + b_twist
    assert mul(4*yp2, image + 2*xp) == mul(numerator, numerator)
    assert mul(f, x - 1728) == R(-13824)

    def paired(poly):
        pairs = []
        for a in range(1, (h+1)//2):
            u, v = evaluate_at(poly, *points[a])
            other_u, other_v = evaluate_at(poly, *points[h-a])
            assert other_u == u + mul(v, S) and other_v == -v
            pairs.append(u + other_u)
        return pairs

    original, doubled = paired(x), paired(image)
    assert x + sum(original, zero) == R(-int(H[h-1]))
    assert (image + sum(doubled, zero)).degree() <= 0
    return {"H": H, "x": x, "doubled_x": image,
            "original": original, "doubled": doubled, "guards": guards}
