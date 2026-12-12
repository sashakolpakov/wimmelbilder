"""Contract coefficients on a progression, using integer and modular arithmetic."""

from math import gcd
import json
import random


def geometric(length, x, modulus):
    """Return 1+x+...+x^(length-1), including at nonunits."""
    power, total = 1, 0
    for bit in bin(length)[2:]:
        total = total * (1 + power) % modulus
        power = power * power % modulus
        if bit == "1":
            total = (total + power) % modulus
            power = power * x % modulus
    return total


def diagonal_triangle(length, x, z, modulus):
    """Sum x^i z^j over 0 <= j < i < length."""
    size = 0
    value = 0
    for bit in bin(length)[2:]:
        xp, zp = pow(x, size, modulus), pow(z, size, modulus)
        cross = xp * geometric(size, z, modulus) * geometric(size, x, modulus)
        value = ((1 + xp * zp) * value + cross) % modulus
        size *= 2
        if bit == "1":
            value = (value + pow(x, size, modulus) * geometric(size, z, modulus)) % modulus
            size += 1
    return value


def floor_triangle(length, slope, offset, denominator, x, y, modulus):
    """Sum x^i y^j for i in [0,length), 0 <= j < floor((slope*i+offset)/denominator)."""
    total, multiplier = 0, 1
    while length:
        q, slope = divmod(slope, denominator)
        c, offset = divmod(offset, denominator)
        yq, yc = pow(y, q, modulus), pow(y, c, modulus)
        base = geometric(c, y, modulus) * geometric(length, x, modulus)
        if q:
            base += yc * geometric(q, y, modulus) * diagonal_triangle(length, x, yq, modulus)
        total = (total + multiplier * base) % modulus
        x = x * yq % modulus
        multiplier = multiplier * yc % modulus
        height = (slope * (length - 1) + offset) // denominator
        if not height:
            break
        box = geometric(length, x, modulus) * geometric(height, y, modulus)
        total = (total + multiplier * box) % modulus
        multiplier = -multiplier
        length, slope, offset, denominator = height, denominator, denominator - offset + slope - 1, slope
        x, y = y, x
    return total


def progression(n, a, start, stride, length, weight):
    """Sum weight^i [T^(start+i*stride)] Omega/dT for 0 <= i < length."""
    result = 0
    g = gcd(stride, n)
    if (start + 1) % g == 0:
        period = n // g
        first = 0 if period == 1 else (-(start + 1) // g * pow(stride // g, -1, period)) % period
        if first < length:
            count = 1 + (length - 1 - first) // period
            result -= pow(weight, first, n) * geometric(count, pow(weight, period, n), n)
    inv_a = pow(a, -1, n)
    for parity in range(min(2, length)):
        initial = start + stride * parity
        first_k = 1 if initial % 2 else 2
        count = 1 + (length - 1 - parity) // 2
        x = weight * weight * pow(inv_a, stride, n) % n
        y = pow(a, n, n)
        subtotal = floor_triangle(count, 2 * stride, initial + (2 - first_k) * n, 2 * n, x, y, n)
        scale = pow(weight, parity, n) * pow(a, (n * first_k - initial) // 2, n)
        result -= (1 - a) * inv_a * scale * subtotal
    return result % n


def coefficients(n, a, last):
    """Ordinary power series from numerator and denominator polynomials."""
    numerator = {n-1: -a, n: a-1, n+1: 1}
    terms = {2: -1, n: -a, n+2: 1}
    values = []
    for degree in range(last + 1):
        known = sum(coef * values[degree-i] for i, coef in terms.items() if degree >= i)
        values.append((numerator.get(degree, 0) - known) * pow(a, -1, n) % n)
    return values


def main():
    rng = random.Random(202612122107)
    for _ in range(650):
        mod = rng.choice([8, 15, 21, 25, 35, 49])
        size, slope, offset, den = rng.randrange(24), rng.randrange(40), rng.randrange(25), rng.randrange(1, 24)
        x, y = rng.randrange(mod), rng.randrange(mod)
        want = sum(pow(x, i, mod) * sum(pow(y, j, mod) for j in range((slope*i+offset)//den))
                   for i in range(size)) % mod
        assert floor_triangle(size, slope, offset, den, x, y, mod) == want
    for _ in range(350):
        n = rng.choice([9, 15, 21, 25, 35, 49, 55, 77])
        a = rng.choice([a for a in range(1, n) if gcd(a, n)==1])
        start, step, length, weight = rng.randrange(200), rng.randrange(25), rng.randrange(24), rng.randrange(n)
        series = coefficients(n, a, start + step*length)
        want = sum(pow(weight, i, n)*series[start+i*step] for i in range(length)) % n
        assert progression(n, a, start, step, length, weight) == want
    n, a = 1000003 * 1000033, 17
    start, step, length, weight = 2**116+41, 2**89+7, 2**158+23, 21
    result = progression(n, a, start, step, length, weight)
    cut = length//3
    first = progression(n, a, start, step, cut, weight)
    second = progression(n, a, start+step*cut, step, length-cut, weight)
    assert (first+pow(weight,cut,n)*second) % n == result
    print(json.dumps({"floor_triangle_checks":650, "series_progression_checks":350,
                      "large_progression_length":str(length), "modulus":n, "result":result,
                      "concatenation_pass":True}, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
