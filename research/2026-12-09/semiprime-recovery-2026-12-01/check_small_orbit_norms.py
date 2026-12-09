"""Evaluate a quadratic or cubic orbit norm. Run --self-test for exact checks."""

import argparse
from itertools import combinations
from math import comb, gcd


def quotient_product(left, right, n, u):
    """Multiply coefficient lists in (Z/nZ)[z]/(z**b-u)."""
    b = len(left)
    result = [0] * b
    for i, a in enumerate(left):
        for j, c in enumerate(right):
            degree = i + j
            if degree < b:
                result[degree] += a * c
            else:
                result[degree - b] += u * a * c
    return [value % n for value in result]


def orbit_norm(n, b, u):
    """Return the multiplication determinant of (1+z)**n-1-z**n, modulo n."""
    if n < 2 or b not in (2, 3):
        raise ValueError("expected n >= 2 and b equal to 2 or 3")
    u %= n
    result = [1] + [0] * (b - 1)
    base = [1, 1] + [0] * (b - 2)
    exponent = n
    while exponent:
        if exponent & 1:
            result = quotient_product(result, base, n, u)
        exponent //= 2
        if exponent:
            base = quotient_product(base, base, n, u)
    result[0] -= 1
    result[n % b] -= pow(u, n // b, n)

    if b == 2:
        a, c = result
        return (a*a - u*c*c) % n
    a, c, d = result
    return (a**3 + u*c**3 + u*u*d**3 - 3*u*a*c*d) % n


def scalar_tests(n, t):
    """Return the ordinary defect and the defect of P(t)=t**2-t+1."""
    power = pow(t, n, n)
    polynomial = t*t - t + 1
    return ((pow(1 + t, n, n) - 1 - power) % n,
            (pow(polynomial, n, n) - (power*power - power + 1)) % n)


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def common_root(first, second, prime):
    """A positive-degree gcd over F_prime detects roots in its algebraic closure."""
    first, second = trim(first.copy()), trim(second.copy())
    while second:
        inverse = pow(second[-1], -1, prime)
        while len(first) >= len(second):
            shift = len(first) - len(second)
            coefficient = first[-1] * inverse
            for j, value in enumerate(second):
                first[j + shift] = (first[j + shift] - coefficient*value) % prime
            trim(first)
        first, second = second, first
    return len(first) > 1


def local_counts(n, prime):
    # In characteristic prime, f_n = f_(n/prime)**prime. Build the smaller
    # polynomial from binomial coefficients independently of quotient powering.
    other = n // prime
    defect = [0] + [comb(other, j) % prime for j in range(1, other)]
    counts = [0, 0, 0, 0]
    for t in range(1, prime):
        ordinary, cyclotomic = scalar_tests(n, t)
        counts[0] += ordinary % prime == 0
        counts[1] += cyclotomic % prime == 0
        for j, b in enumerate((2, 3), start=2):
            modulus = [(-t) % prime] + [0] * (b - 1) + [1]
            hit = common_root(defect, modulus, prime)
            assert hit == (orbit_norm(n, b, t) % prime == 0), (n, prime, b, t)
            counts[j] += hit
    return counts


def self_test():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    pairs = list(combinations(primes, 2))
    for p, q in pairs:
        n = p*q
        at_p = local_counts(n, p)
        at_q = local_counts(n, q)
        # A proper gcd occurs at exactly one prime. Count unit parameters by CRT.
        counts = [a*(q-1-c) + c*(p-1-a) for a, c in zip(at_p, at_q)]
        ordinary, cyclotomic, quadratic, cubic = counts
        assert quadratic <= 2*ordinary, (n, counts)
        assert cubic <= 10*ordinary + 11*cyclotomic, (n, counts)
        if n in (35, 143, 943):
            direct = [0] * 4
            for t in range(1, n):
                if gcd(t, n) == 1:
                    values = (*scalar_tests(n, t), orbit_norm(n, 2, t), orbit_norm(n, 3, t))
                    for j, value in enumerate(values):
                        direct[j] += 1 < gcd(value, n) < n
            assert direct == counts, (n, direct, counts)

    n, t = 943, 166
    u = pow(t, 3, n)
    values = (*scalar_tests(n, t), orbit_norm(n, 3, u))
    assert (u, values) == (746, (907, 736, 805))
    assert tuple(gcd(value, n) for value in values) == (1, 23, 23)
    # With a primitive cube root w, f_n(t*w)=0 at 23, but f_n(t) is nonzero.
    # t**2+t*x+x**2 is the minimal polynomial of t*w at both 23 and 41.
    for prime in (23, 41):
        other = n // prime
        defect = [0] + [comb(other, j) % prime for j in range(1, other)]
        assert common_root(defect, [t*t % prime, t % prime, 1], prime) == (prime == 23)
    print(f"Passed exact unit counts on {len(pairs)} prime pairs and full CRT scans on 35, 143, 943.")
    print(f"N={n}, t={t}, U={u}: ordinary={values[0]}, P-test={values[1]}, cubic={values[2]}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, nargs="?")
    parser.add_argument("b", type=int, choices=(2, 3), nargs="?")
    parser.add_argument("U", type=int, nargs="?")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        if not __debug__:
            parser.error("run --self-test without Python's -O option")
        if any(value is not None for value in (args.N, args.b, args.U)):
            parser.error("use --self-test on its own")
        self_test()
        return
    if None in (args.N, args.b, args.U) or args.N < 2:
        parser.error("supply N b U with N >= 2, or run --self-test")
    norm = orbit_norm(args.N, args.b, args.U)
    divisor = gcd(args.N, norm)
    print(f"norm mod N = {norm}")
    print(f"gcd(norm, N) = {divisor}")
    if 1 < divisor < args.N:
        print(f"proper factor = {divisor}")


if __name__ == "__main__":
    main()
