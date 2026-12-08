"""Exact checks of the projector identities on fixed, small factored fixtures."""
import json


def character(x, prime):
    residue = pow(x % prime, (prime - 1) // 2, prime)
    return -1 if residue == prime - 1 else residue


def convolution(left, right, modulus):
    size = len(left)
    result = [0] * size
    for i, a in enumerate(left):
        if a:
            for j, b in enumerate(right):
                if b:
                    result[(i + j) % size] += a * b
    return [x % modulus for x in result]


fixtures = [(3, 5), (3, 7), (5, 7), (7, 11), (11, 13)]
precisions = [1, 2, 3, 5, 8]
cases = 0
coefficient_comparisons = 0
correction_bits = 0
for p, q in fixtures:
    n = p * q
    squares = [0] * n
    for y in range(n):
        squares[y * y % n] += 1
    for selected in (p, q):
        complement = n // selected
        values = [character(x, selected) for x in range(n)]
        for bits in precisions:
            modulus = 1 << bits
            inverse_n = pow(n, -1, modulus)
            inverse_q = pow(complement, -1, modulus)
            exact = [((inverse_q if x % selected == 0 else 0)
                      - inverse_n) % modulus for x in range(n)]
            lifted = [value % 2 for value in values]
            precision = 1
            while precision < bits:
                precision = min(2 * precision, bits)
                step_modulus = 1 << precision
                square = convolution(lifted, lifted, step_modulus)
                cube = convolution(square, lifted, step_modulus)
                lifted = [(3 * a - 2 * b) % step_modulus
                          for a, b in zip(square, cube)]
            assert lifted == exact
            assert convolution(squares, lifted, modulus) == [
                value % modulus for value in values]
            scale = character(-1, selected) * n * complement
            assert convolution(values, values, modulus) == [
                scale * value % modulus for value in exact]
            assert (1 + n * lifted[0]) % modulus == selected % modulus
            coefficient_comparisons += 3 * n
            cases += 1
        inverse_n = pow(n, -1, 4)
        positive_bit = ((1 + inverse_n) // 2) % 2
        for x in range(1, n):
            if x % p and x % q:
                e = -inverse_n % 4
                bit = ((values[x] - e) // 2) % 2
                recovered = 1 if bit == positive_bit else -1
                assert recovered == values[x]
                correction_bits += 1

print(json.dumps({
    "fixture_prime_pairs": fixtures,
    "dyadic_precisions": precisions,
    "orientation_precision_cases": cases,
    "coefficient_comparisons": coefficient_comparisons,
    "unit_correction_bits": correction_bits,
    "result": "all exact comparisons passed",
    "scope": "Fixed toy identities; no acquisition-time claim."
}, indent=2))
