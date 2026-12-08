"""Fixed toy fixtures for prime-power constants and rational reconstruction."""
from fractions import Fraction
from math import gcd, prod
import json


def cyclic(a, b, modulus):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[(i + j) % n] += x * y
    return [x % modulus for x in out]


def reconstruct(v, modulus, bound):
    a, b = v, modulus
    j0, j1, d0, d1 = 0, 1, 1, 0
    found = set()
    while b:
        digit, remainder = divmod(a, b)
        j = digit * j1 + j0
        d = digit * d1 + d0
        numerator = v * d - j * modulus
        if (1 <= d <= bound and abs(numerator) <= bound
                and gcd(numerator, d) == 1 and gcd(d, modulus) == 1):
            found.add(Fraction(numerator, d))
        j0, j1, d0, d1 = j1, j, d1, d
        a, b = b, remainder
    assert len(found) == 1
    return found.pop()


factor_fixtures = [((3, 2),), ((3, 1), (5, 1)),
                   ((3, 2), (5, 1)), ((3, 2), (7, 1)),
                   ((3, 1), (5, 2)), ((3, 1), (5, 1), (7, 1)),
                   ((3, 2), (5, 2))]
records = []
for factors in factor_fixtures:
    n = prod(p ** e for p, e in factors)
    k = (2 * n * n).bit_length()
    modulus = 1 << k
    assert modulus > 2 * n * n
    base = [0] * n
    for y in range(n):
        base[y * y % n] += 1
    inverse = [1] + [0] * (n - 1)
    precision = 1
    while precision < k + 1:
        precision = min(2 * precision, k + 1)
        stage_modulus = 1 << precision
        error = [-x for x in cyclic(base, inverse, stage_modulus)]
        error[0] += 2
        inverse = cyclic(inverse, error, stage_modulus)
    assert cyclic(base, inverse, 2 * modulus) == [1] + [0] * (n - 1)
    units = proper_patterns = successful_denominators = cancellations = 0
    for u in range(1, n):
        if gcd(u, n) != 1:
            continue
        units += 1
        square_sum = [0] * n
        for y in range(n):
            square_sum[u * y * y % n] += 1
        quotient_constant = sum(square_sum[i] * inverse[-i % n]
                                for i in range(n)) % (2 * modulus)
        assert quotient_constant % 2 == 1
        idempotent_constant = ((1 - quotient_constant) // 2) % modulus
        residue = (1 - 2 * idempotent_constant) % modulus
        expected = Fraction(1)
        negative = 0
        unreduced_denominator = 1
        for p, e in factors:
            if pow(u % p, (p - 1) // 2, p) == p - 1:
                negative += 1
                numerator = (2 + (p - 1) * (-p) ** e) // (p + 1)
                assert numerator % p == 2 % p and 0 < abs(numerator) < p ** e
                expected *= Fraction(numerator, p ** e)
                unreduced_denominator *= p ** e
        assert residue == expected.numerator * pow(expected.denominator, -1, modulus) % modulus
        recovered = reconstruct(residue, modulus, n)
        assert recovered == expected
        d = recovered.denominator
        cancellations += d != unreduced_denominator
        successful_denominators += 1 < d < n
        if 0 < negative < len(factors):
            proper_patterns += 1
            assert 1 < d < n and n % d == 0
    assert proper_patterns * (1 << len(factors)) == units * ((1 << len(factors)) - 2)
    records.append({"N": n, "prime_powers": factors, "units": units,
                    "proper_sign_patterns": proper_patterns,
                    "successful_denominators": successful_denominators,
                    "cross_cancellations": cancellations})

print(json.dumps({"fixtures": records, "total_unit_cases": sum(r["units"] for r in records),
                  "result": "all exact comparisons passed",
                  "scope": "Fixed toy inputs with supplied factors; no coefficient acquisition bound."}, indent=2))
