"""Score two public signed words against the true factor-sum frequency.

The words use only N. Factors supplied to the retrospective score choose
one frequency per grid. This is a finite test, not a factoring benchmark.
"""

from math import gcd, isqrt, log2

import numpy as np


def primes_in_band(bound):
    sieve = bytearray(b"\x01") * (2 * bound)
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(2 * bound - 1) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes((2 * bound - 1 - p * p) // p + 1)
    return [p for p in range(bound, 2 * bound) if sieve[p]]


def jacobi(a, n):
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def public_words(n, b, symbols):
    """Base-B words; multiplication by (-1)^j gives the doubled-grid records."""
    if gcd(n, b) != 1:
        raise ValueError("auxiliary modulus shares a factor with N")
    j = np.arange(b, dtype=np.int64)
    rem = (j * (n % b)) % b
    # b*k == -rem and b*(k+1) == b-rem (mod n).
    first = jacobi(-b, n) * symbols[rem]
    adjacent = jacobi(-1, n) * symbols[rem] * symbols[b - rem]
    return first, adjacent


def score(p, q, bounds):
    n = p * q
    symbols = np.array([jacobi(int(r), n) for r in range(2 * max(bounds) + 1)])
    for y in bounds:
        grids = primes_in_band(y)
        total = 0.0
        score_sum = np.zeros(3)
        for b in grids:
            first, adjacent = public_words(n, b, symbols)
            k = (1 + p + q - b) // 2 % b
            j = np.arange(b, dtype=np.int64)
            wave = np.exp((-2j * np.pi / b) * (k * j % b))
            vals = [abs(np.sum(first * wave)) / b, abs(np.sum(adjacent * wave)) / b,
                    1 / b**0.5]
            weight = log2(b)
            total += weight
            score_sum += weight * np.array(vals)
            if y == bounds[0]:
                for t in (0, 1, b // 2, b - 1):
                    x = t * n // b
                    assert first[t] == jacobi(x, n)
                    assert adjacent[t] == jacobi(x, n) * jacobi(x + 1, n)
        avg = score_sum / total
        theta = (log2(2 * (n + 1)) / total)**0.5
        print(f"{n.bit_length():3} {y:6} {len(grids):4}  {avg[0]:.6f}  "
              f"{avg[1]:.6f}  {avg[2]:.6f}  {theta:.6f}")


if __name__ == "__main__":
    print("bits      Y #primes   single   adjacent    chirp     theta")
    bounds = (512, 2048, 8192, 32768)
    score(1000000000000000000000000007639, 1618033988749894848204586846733, bounds)
    score(2**89 - 1, 2**107 - 1, bounds)
