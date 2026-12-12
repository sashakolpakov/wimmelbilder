#!/usr/bin/env python3
"""Exact, deterministic finite controls; see protocol.md for scope."""

from collections import Counter
import json
from math import gcd


def character(a, p):
    a %= p
    if a == 0:
        return 0
    b = pow(a, (p - 1) // 2, p)
    assert b in (1, p - 1)
    return 1 if b == 1 else -1


def curve_fixture(p):
    coefficient = -(34 ** 2) % p
    roots = sorted({0, 34 % p, -34 % p})
    assert len(roots) == 3

    def on_curve(point):
        if point is None:
            return True
        x, y = point
        return (y * y - x * x * x - coefficient * x) % p == 0

    points = [None] + [(x, y) for x in range(p) for y in range(p)
                       if on_curve((x, y))]
    index = {point: i for i, point in enumerate(points)}

    def add(left, right):
        if left is None:
            return right
        if right is None:
            return left
        x, y = left
        u, v = right
        if x == u and (y + v) % p == 0:
            return None
        if left == right:
            slope = (3 * x * x + coefficient) * pow(2 * y, -1, p) % p
        else:
            slope = (v - y) * pow(u - x, -1, p) % p
        new_x = (slope * slope - x - u) % p
        answer = (new_x, (slope * (x - new_x) - y) % p)
        assert on_curve(answer)
        return answer

    size = len(points)
    table = [[index[add(left, right)] for right in points] for left in points]
    for i in range(size):
        assert table[0][i] == table[i][0] == i
        assert any(table[i][j] == 0 for j in range(size))
        for j in range(size):
            assert table[i][j] == table[j][i]
            for k in range(size):
                assert table[table[i][j]][k] == table[i][table[j][k]]

    doubles = {table[i][i] for i in range(size)}
    rows = []
    columns = []
    for e in roots:
        derivative = 1
        for other in roots:
            if other != e:
                derivative = derivative * (e - other) % p

        def delta(point):
            if point is None:
                return 1
            if point == (e, 0):
                return derivative
            return (point[0] - e) % p

        values = [delta(point) for point in points]
        assert all(value != 0 for value in values)
        signs = [character(value, p) for value in values]
        assert set(signs) == {-1, 1}
        for i in range(size):
            for j in range(size):
                assert signs[table[i][j]] == signs[i] * signs[j]
                square_ratio = values[table[i][j]] * values[i] * values[j] % p
                assert character(square_ratio, p) == 1
        columns.append(signs)
        special = []
        for point in [None] + [(root, 0) for root in roots]:
            j = index[point]
            special.append({"point": "O" if point is None else list(point),
                            "extended_value": values[j], "sign": signs[j]})
        rows.append({
            "torsion_abscissa": e,
            "special_values": special,
            "sign_counts": {str(s): signs.count(s) for s in (-1, 1)},
            "translated_matrix_entries_checked": size * size,
            "rank_over_Q": 1,
            "negative_arithmetic_translation_constants": signs.count(-1),
        })

    patterns = [tuple(column[i] for column in columns) for i in range(size)]
    population = Counter(patterns)
    assert len(population) == 4
    assert all(pattern[0] * pattern[1] * pattern[2] == 1 for pattern in patterns)
    kernel = {i for i, pattern in enumerate(patterns) if pattern == (1, 1, 1)}
    assert kernel == doubles
    assert set(population.values()) == {size // 4}

    # Literal ordinary signs, with an arbitrary 0 at the pole, do not obey
    # the extended group identity. Preserve a deterministic example.
    e = roots[0]
    naive = [0 if point is None else character(point[0] - e, p) for point in points]
    counterexample = next((i, j) for i in range(1, size) for j in range(1, size)
                          if naive[table[i][j]] != naive[i] * naive[j])
    i, j = counterexample
    return {
        "prime": p, "curve_coefficient": coefficient, "group_order": size,
        "doubles_order": len(doubles), "associativity_triples_checked": size ** 3,
        "three_coordinate_patterns": [
            {"pattern": list(pattern), "count": count}
            for pattern, count in sorted(population.items())],
        "joint_squareclass_rank_F2": 2,
        "extended_joint_kernel_equals_doubles": True,
        "coordinates": rows,
        "ordinary_zero_convention_counterexample": {
            "torsion_abscissa": e,
            "P": list(points[i]), "Q": list(points[j]),
            "sum": "O" if points[table[i][j]] is None else list(points[table[i][j]]),
            "lhs": naive[table[i][j]], "rhs": naive[i] * naive[j]},
    }


def mul(left, right, modulus, radicand):
    a, b = left
    c, d = right
    return ((a * c + radicand * b * d) % modulus,
            (a * d + b * c) % modulus)


def algebra_power(value, exponent, modulus, radicand):
    answer = (1, 0)
    while exponent:
        if exponent & 1:
            answer = mul(answer, value, modulus, radicand)
        value = mul(value, value, modulus, radicand)
        exponent >>= 1
    return answer


def frobenius_fixture():
    n, radicand = 77, 2
    native = [(p, character(radicand, p)) for p in (7, 11)]
    crt = next(c for c in range(n) if all(c % p == sign % p for p, sign in native))
    ordinary = pow(radicand, (n - 1) // 2, n)
    assert crt == 43 and ordinary == 25
    assert crt * crt % n == 1
    assert ordinary * ordinary % n != 1
    local_checks = 0
    for p, sign in native:
        for a in range(p):
            for b in range(p):
                assert algebra_power((a, b), p, p, radicand) == (a, sign * b % p)
                local_checks += 1
    t_power = algebra_power((0, 1), n, n, radicand)
    plus_one_power = algebra_power((1, 1), n, n, radicand)
    assert t_power == (0, ordinary)
    public_generator_sum = (1, ordinary)
    assert plus_one_power != public_generator_sum
    native_image_t = (0, crt)
    assert mul(native_image_t, native_image_t, n, radicand) == (radicand, 0)
    return {
        "n": n, "radicand": radicand,
        "reference_native_characters": [{"prime": p, "sign": sign} for p, sign in native],
        "native_CRT_coefficient": crt,
        "native_coefficient_square_mod_n": crt * crt % n,
        "native_factor_gcds": [gcd(crt - 1, n), gcd(crt + 1, n)],
        "ordinary_power_exponent": (n - 1) // 2,
        "ordinary_power_coefficient": ordinary,
        "ordinary_coefficient_square_mod_n": ordinary * ordinary % n,
        "ordinary_gcds": [gcd(ordinary - 1, n), gcd(ordinary + 1, n)],
        "local_all_element_frobenius_checks": local_checks,
        "T_to_n": list(t_power),
        "one_plus_T_to_n": list(plus_one_power),
        "one_plus_T_to_n_if_additive": list(public_generator_sum),
        "native_CRT_requires_reference_factors": True,
    }


def symmetric_dimensions():
    answer = []
    for k in range(9):
        basis = [(k - j, j) for j in range(k + 1)]
        fixed = [monomial for monomial in basis if monomial[1] % 2 == 0]
        assert len(basis) == k + 1
        assert len(fixed) == k // 2 + 1
        answer.append({"k": k, "rank_two_symmetric_dimension": len(basis),
                       "specified_involution_fixed_dimension": len(fixed),
                       "rank_one_symmetric_dimension": 1})
    return answer


def main():
    curves = [curve_fixture(p) for p in (59, 79)]
    output = {
        "scope": "exact finite algebraic controls; no hidden-prime acquisition",
        "curves": curves,
        "total_translated_sign_entries": sum(
            row["translated_matrix_entries_checked"] for curve in curves
            for row in curve["coordinates"]),
        "total_associativity_triples": sum(curve["associativity_triples_checked"] for curve in curves),
        "native_frobenius": frobenius_fixture(),
        "symmetric_dimension_controls": symmetric_dimensions(),
        "status": "PASS",
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
