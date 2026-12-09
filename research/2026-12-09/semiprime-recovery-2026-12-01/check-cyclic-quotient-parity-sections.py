"""Exact fixed-fixture checks of cyclic sections and the terminal quotient."""

import json


def multiply(left, right, modulus):
    result = {}
    for i, a in left.items():
        for j, b in right.items():
            result[i + j] = result.get(i + j, 0) + a * b
    return {i: a % modulus for i, a in result.items() if a % modulus}


def fold(polynomial, n, modulus):
    result = {}
    for exponent, coefficient in polynomial.items():
        index = exponent % n
        result[index] = (result.get(index, 0) + coefficient) % modulus
    return {i: a for i, a in result.items() if a}


def paired_lift(n, u):
    return {0: 1, **{u * y * y: 2 for y in range(1, (n + 1) // 2)}}


def ordinary_quotient(n, u, bits):
    modulus = 1 << bits
    negative_tail = {i: -2 for i in paired_lift(n, 1) if i}
    power = {0: 1}
    inverse = {}
    for _ in range(bits):
        for i, a in power.items():
            inverse[i] = (inverse.get(i, 0) + a) % modulus
        power = multiply(power, negative_tail, modulus)
    return multiply(paired_lift(n, u), inverse, modulus)


def cyclic_quotient(n, u, bits):
    inverse = {0: 1}
    precision = 1
    while precision < bits:
        precision = min(2 * precision, bits)
        modulus = 1 << precision
        error = {
            i: -a for i, a in fold(multiply(paired_lift(n, 1), inverse, modulus),
                                    n, modulus).items()
        }
        error[0] = error.get(0, 0) + 2
        inverse = fold(multiply(inverse, error, modulus), n, modulus)
    modulus = 1 << bits
    assert fold(multiply(paired_lift(n, 1), inverse, modulus), n, modulus) == {0: 1}
    return fold(multiply(paired_lift(n, u), inverse, modulus), n, modulus)


def update(polynomial, parity, n, modulus):
    result = {}
    for exponent, coefficient in polynomial.items():
        matching = exponent if exponent % 2 == parity else exponent + n
        index = (matching - parity) // 2
        result[index] = (result.get(index, 0) + coefficient) % modulus
    return {i: a for i, a in result.items() if a}


def fixture(n, u, bits):
    modulus = 1 << bits
    initial = ordinary_quotient(n, u, bits)
    canonical = cyclic_quotient(n, u, bits)
    assert fold(initial, n, modulus) == canonical
    degree = max(initial)
    target = n * max(1, (degree + n - 1) // n)
    polynomial = initial
    scale, offset, steps = 1, 0, 0
    while scale <= target:
        parity = (target // scale) % 2
        prior = fold(polynomial, n, modulus)
        polynomial = update(polynomial, parity, n, modulus)
        inverse_two = pow(2, -1, n)
        expected_section = {((i - parity) * inverse_two) % n: a
                            for i, a in prior.items()}
        assert fold(polynomial, n, modulus) == expected_section
        offset += parity * scale
        scale *= 2
        steps += 1
        inverse_scale = pow(scale, -1, n)
        expected_total = {((i - offset) * inverse_scale) % n: a
                          for i, a in canonical.items()}
        assert fold(polynomial, n, modulus) == expected_total
    assert offset == target
    assert max(polynomial) <= (degree + n * (scale - 1) - target) // scale
    assert max(polynomial) < n
    assert polynomial == canonical
    if (n, u) == (15, 11):
        assert polynomial.get(0, 0) == -pow(3, -1, modulus) % modulus
    return steps


pairs = [(9, 2), (15, 11), (21, 5), (35, 2)]
precisions = [1, 2, 4, 6]
updates = sum(fixture(n, u, bits) for n, u in pairs for bits in precisions)
print(json.dumps({
    "fixture_pairs": pairs,
    "precisions": precisions,
    "terminal_cases": len(pairs) * len(precisions),
    "boundary_and_section_checks": 2 * updates,
    "result": "all exact comparisons passed",
}, indent=2))
