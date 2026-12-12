"""Exact cyclic traces, computed without prime factors. Requires python-flint."""
from functools import lru_cache
from math import gcd, isqrt
import json
from flint import fmpq_poly as Poly

X = Poly([0, 1])
ONE = Poly([1])


def power_reduced(base, exponent, modulus):
    result = ONE
    while exponent:
        if exponent % 2:
            result = result * base % modulus
        base = base * base % modulus
        exponent //= 2
    return result


def inverse(poly, modulus):
    divisor, coefficient, _ = poly.xgcd(modulus)
    assert divisor == ONE
    return coefficient


def dense_trace(n, strides):
    modulus = X**n - 1
    symbol = ONE
    for stride, multiplicity in strides:
        symbol = symbol * power_reduced(1 - X**(stride % n), multiplicity, modulus) % modulus
    return n**2 * inverse(n - symbol, modulus)[0]


@lru_cache(maxsize=None)
def single_stride_trace(n, order):
    modulus = X**order - n
    shifted = power_reduced(1 - X, n - 1, modulus)
    divisor = (1 - (1 - X) * shifted) % modulus
    value = (X * shifted * inverse(divisor, modulus)) % modulus
    return n * value[0]


def mod_input(rational, n):
    return int(rational.numerator) * pow(int(rational.denominator), -1, n) % n


def prime_powers(n):
    p = 2
    factors = []
    while p * p <= n:
        v = 0
        while n % p == 0:
            n //= p
            v += 1
        if v:
            factors.append((p, v))
        p += 1
    if n > 1:
        factors.append((n, 1))
    return factors


def identify_threshold(n):
    # The search sees only a unit/nonunit bit. It does not use a returned gcd.
    low, high = 0, 1
    queried = []
    def past(index):
        order = 2 * index + 1
        residue = mod_input(single_stride_trace(n, order), n)
        result = gcd(residue, n) > 1
        queried.append([order, result])
        return result
    while not past(high):
        low, high = high, 2 * high
    while high - low > 1:
        mid = (low + high) // 2
        if past(mid):
            high = mid
        else:
            low = mid
    threshold = 2 * high
    for multiplicity in range(1, n.bit_length() + 1):
        candidate = 1 + threshold // multiplicity
        if threshold % multiplicity == 0 and 1 < candidate < n and n % candidate == 0:
            return {"threshold": threshold, "divisor": candidate, "queries": queried}
    raise AssertionError("threshold failed to produce a divisor")


def main():
    single_checks = mixed_checks = 0
    fixtures = []
    for n in range(3, 92, 2):
        factors = prime_powers(n)
        for order in (1, 3, 5, 7, 9, 13):
            value = single_stride_trace(n, order)
            assert value == dense_trace(n, [(1, order)])
            residue = mod_input(value, n)
            for p, v in factors:
                assert residue % p == int(order < v * (p - 1))
            single_checks += 1
        stride = next(a for a in range(2, n) if gcd(a, n) == 1)
        for order in (3, 5, 9):
            value = dense_trace(n, [(1, 1), (stride, order - 1)])
            residue = mod_input(value, n)
            for p, v in factors:
                assert residue % p == int(order < v * (p - 1))
            mixed_checks += 1
    for n in (15, 21, 35, 77, 143, 323, 899):
        root = isqrt(n)
        order = root - int(root % 2 == 0)
        residue = mod_input(single_stride_trace(n, order), n)
        assert gcd(residue, n) == prime_powers(n)[0][0]
        fixtures.append([n, order, residue, gcd(residue, n)])
    searches = {}
    for n in (35, 45, 75, 105, 189, 243, 1625):
        result = identify_threshold(n)
        assert result["threshold"] == min(v * (p - 1) for p, v in prime_powers(n))
        searches[n] = result
    print(json.dumps({"dense_single_checks": single_checks, "dense_mixed_checks": mixed_checks,
                      "semiprimes_n_E_trace_gcd": fixtures, "unit_bit_search": searches},
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
