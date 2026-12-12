"""Exact controls on translation spans and the three-copy quotient."""
from itertools import combinations, product
from json import dumps
from math import comb, gcd
from sympy import Matrix, ZZ, Poly, eye, prod, rem, resultant, symbols
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

Z = symbols("Z")


def shift(degree, a):
    return Matrix(degree + 1, degree + 1, lambda i, j:
                  comb(j, i) * (-a) ** (j - i) if i <= j else 0)


def literal(vector, families, offset=0):
    sums = {offset}
    for choices, m in families:
        for unused in range(m):
            sums = {s + c for s in sums for c in choices}
    degree = vector.rows - 1
    return hermite_normal_form(Matrix.hstack(*(shift(degree, a) * vector for a in sorted(sums))))


def compressed(vector, families):
    w = vector
    degree = vector.rows - 1
    offset = 0
    for choices, m in families:
        anchor = choices[0]
        offset += m * anchor
        transforms = [shift(degree, c - anchor) for c in choices]
        for unused in range(min(m, degree)):
            w = hermite_normal_form(Matrix.hstack(*(t * w for t in transforms)))
    return hermite_normal_form(shift(degree, offset) * w)


def joint_control():
    addresses = (0, 2, 13)
    polys = [prod(Z - s - a for a in addresses) for s in addresses]
    assert all(resultant(x, y, Z) == 0 for x, y in combinations(polys, 2))
    columns = [Poly(rem(Z ** i * f, polys[0], Z), Z) for f in polys[1:] for i in range(3)]
    matrix = Matrix(3, len(columns), lambda i, j: columns[j].nth(i))
    smith = smith_normal_form(matrix, domain=ZZ)
    factors = [abs(int(smith[i, i])) for i in range(3)]
    assert factors == [3, 6, 102960]
    lists = [{(s + a) % 22 for a in addresses} for s in addresses]
    assert not set.intersection(*lists)
    roots = [x for x in range(22) if all(int(f.subs(Z, x)) % 22 == 0 for f in polys)]
    divisor = gcd(pow(2, factors[-1], 667) - 1, 667)
    assert roots == [2, 13] and divisor == 23
    return dict(matrix=matrix.tolist(), smith=factors, modular_roots=roots, divisor=divisor)


def main():
    small = large = 0
    for e in range(1, 5):
        v = Matrix([4 * j - 3 for j in range(e)] + [1])
        for palette in ((2, 3, 5), (-3, 1), (4,)):
            second = (-2, 4)
            for a, b in product(range(7), range(4)):
                family = [(palette, a), (second, b)]
                assert compressed(v, family) == literal(v, family)
                small += 1
            a, b = 2 ** 80 + 13, 3 ** 51
            reference = [(palette, e), (second, e)]
            shift_base = (a - e) * palette[0] + (b - e) * second[0]
            assert compressed(v, [(palette, a), (second, b)]) == literal(v, reference, shift_base)
            large += 1
    record = joint_control()
    record.update(small_repeat_lattices=small, binary_repeat_lattices=large)
    print(dumps(record, sort_keys=True, indent=2, default=int))


if __name__ == "__main__":
    main()
