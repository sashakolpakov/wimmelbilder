"""Recover a semiprime from two accurate anonymous parity means per prime grid."""

from fractions import Fraction
from math import cos, gcd, isqrt, pi


def auxiliary_primes():
    primes = [2]
    candidate = 3
    while True:
        is_prime = True
        for p in primes:
            if p * p > candidate:
                break
            if candidate % p == 0:
                is_prime = False
                break
        if is_prime:
            primes.append(candidate)
            yield candidate
        candidate += 2


def sum_square_residue(b, first, second):
    """Recover p²+q² modulo b from the two parity means."""
    product = round(abs(first) * Fraction(b**3, b - 1))
    double_product = round(second * Fraction(b**3, b - 2))
    total, remainder = divmod(4 * product + b**2 - double_product, 2 * b)
    if remainder or not (0 <= product <= b**2 and 0 <= total <= 2 * b):
        raise ValueError("parity means did not decode to consistent integer moments")
    # The caller adds 2*N to get the square of the factor sum.
    return (2 * b**2 - 2 * b * total + total**2 - 2 * product) % b


def recover(n, read_mean):
    """read_mean(m, b) returns an accurate rational mean after the model screen."""
    residue, modulus = 0, 1
    for b in auxiliary_primes():
        divisor = gcd(b, n)
        if 1 < divisor < n:
            return divisor, n // divisor
        first = read_mean(n // (2 * b), b)
        second = read_mean(n // b, b)
        target = sum_square_residue(b, first, second) + 2 * n
        residue += modulus * ((target - residue) * pow(modulus, -1, b) % b)
        modulus *= b
        if modulus > (n + 1) ** 2:
            break
    s = isqrt(residue)
    delta = s * s - 4 * n
    if s * s == residue and delta >= 0:
        r = isqrt(delta)
        smaller = (s - r) // 2
        if r * r == delta and (s - r) % 2 == 0 and 1 < smaller < n and n % smaller == 0:
            return smaller, n // smaller
    raise ValueError("no verified divisor from the measured residues")


def triangle(numerator, denominator):
    whole, remainder = divmod(numerator, denominator)
    value = Fraction(denominator - 2 * remainder, denominator)
    return value if whole % 2 == 0 else -value


def anchored_residue_mask(n, b, square_mod_n=None):
    """Exact zero-start sign for prime b = 1 mod 4 coprime to n.

    On the positive Legendre branch the caller supplies whether b is a square
    modulo n. The negative branch uses only n and b.
    """
    if b < 5 or b % 4 != 1 or n % 2 == 0 or gcd(n, b) != 1:
        raise ValueError("expected odd n and a coprime prime b = 1 mod 4")
    jacobi = pow(n, (b - 1) // 2, b)
    if jacobi == b - 1:
        exponent = sum(j * n // b for j in range(1, (b + 1) // 2)
                       if pow(j, (b - 1) // 2, b) == 1)
        return (-1) ** (exponent % 2)
    if jacobi != 1:
        raise ValueError("b must be prime")
    if square_mod_n is None:
        raise ValueError("the positive branch needs the quadratic-residuosity bit")
    phase = pow(n, (b - 1) // 4, b)
    sign = 1 if phase == 1 else -1
    return sign if square_mod_n else -sign


def reference_checks():
    from dark_window_oracle import exact_mean

    # The factors are available to the fixture; the decoder gets only rounded means.
    p = 1000000000000000000000000007639
    q = 1618033988749894848204586846733
    n = p * q
    requested = []
    max_scaled_error = Fraction()

    def read_mean(m, b):
        nonlocal max_scaled_error
        j = 1 if m == n // (2 * b) else 2
        ideal = (1 - Fraction(j, b)) * triangle(j * p, 2 * b) * triangle(j * q, 2 * b)
        value = exact_mean(p, q, m)
        max_scaled_error = max(max_scaled_error, b * b * abs(value - ideal))
        assert b * b * abs(value - ideal) <= Fraction(1, 48)
        requested.append(b)
        unit = 64 * b**2
        return Fraction(round(value * unit), unit)

    assert recover(n, read_mean) == (p, q)
    print(f"{n.bit_length()}-bit N: {len(requested)} rounded means, "
          f"largest auxiliary prime {max(requested)}, both factors verified")
    print(f"Largest B^2 times exact grid-model error: {float(max_scaled_error):.4g}")

    for b in (5, 7, 11, 13, 17, 29, 47):
        width_means = [exact_mean(p, q, j * n // b) for j in range(2 * b)]
        coefficients = [
            sum(float(value) * cos(pi * j * k / b) for j, value in enumerate(width_means))
            / (2 * b)
            for k in range(2 * b)
        ]
        kept = [k for k, value in enumerate(coefficients) if value >= 1 / 32]
        target = (1 + p + q) % (2 * b)
        assert target in kept and len(kept) <= 42
        print(f"B={b}: raw coefficient at target {coefficients[target]:.5f}, "
              f"{len(kept)} frequencies retained")

    assert anchored_residue_mask(323, 13) == -1
    prime_pool = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    branches = [0, 0]
    for b in (5, 13, 17, 29, 37, 41):
        mask = [j for j in range(1, (b + 1) // 2) if pow(j, (b - 1) // 2, b) == 1]
        for pos, p in enumerate(prime_pool):
            for q in prime_pool[pos + 1:]:
                n = p * q
                if n % b == 0:
                    continue
                raw_exponent = 0
                for j in mask:
                    raw_exponent += sum(gcd(i, n) > 1 for i in range(1, j * n // b + 1))
                positive = pow(n, (b - 1) // 2, b) == 1
                qr = pow(b, (p - 1) // 2, p) == pow(b, (q - 1) // 2, q) == 1
                result = anchored_residue_mask(n, b, qr if positive else None)
                assert result == (-1) ** (raw_exponent % 2)
                branches[positive] += 1
    print(f"Anchored masks matched direct dark-site counts on {branches[0]} "
          f"public cases and {branches[1]} cases with a supplied residuosity bit")


if __name__ == "__main__":
    reference_checks()
