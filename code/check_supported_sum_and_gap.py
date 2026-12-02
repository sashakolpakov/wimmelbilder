"""Reproduce the partial-prime-power example in notes/supported-sum-and-gap.md.

Run with Python 3 and python-flint. All search inputs are public.
"""

from math import gcd, isqrt, prod

from flint import fmpz_mat, fmpz_poly


def legendre_polynomial_constant(n, prime_powers):
    modulus = prod(prime**cap for prime, cap in prime_powers)
    constant = 0
    for prime, cap in prime_powers:
        power = prime**cap
        other = modulus // power
        symbol = pow(n, (prime - 1) // 2, prime)
        assert symbol in (1, prime - 1) and prime % 4 == 3
        sign = 1 if symbol == 1 else -1
        constant += sign * n * other * pow(other, -1, power)
    return modulus, constant % modulus


def scaled_basis(n, modulus, constant, centre, radius, dimension, u, v):
    z = fmpz_poly([0, 1])
    shifted = z + centre
    quadratic = shifted**2 - constant
    rows = []
    for degree in range(dimension):
        pairs = degree // 2
        left = modulus**v * n**max(0, u - degree)
        right = n**u * modulus**max(0, v - pairs)
        lead = gcd(left, right)
        bezout_left = pow(left // lead, -1, right // lead)
        bezout_right = (lead - bezout_left * left) // right
        row = (bezout_left * left * shifted**degree
               + bezout_right * right * z**(degree % 2) * quadratic**pairs)
        assert row[degree] == lead
        # Subtract earlier rows to keep the same lattice with smaller entries.
        for index in reversed(range(degree)):
            row -= (row[index] // rows[index][index]) * rows[index]
        rows.append(row)
    return fmpz_mat([[row[j] * radius**j for j in range(dimension)] for row in rows])


def replay():
    n = 1772125019839
    modulus, constant = legendre_polynomial_constant(n, [(3, 6), (7, 5)])
    centre, radius, dimension = 3 * isqrt(n) // 4, 3500, 16
    lower = centre - radius
    u = max(k for k in range(dimension) if n**k <= lower**dimension)
    for calls, bit in enumerate(reversed(range(modulus.bit_length())), start=1):
        threshold = 2**bit
        v = max(k for k in range(dimension // 2 + 1)
                if modulus**(2 * k) <= threshold**dimension)
        basis = scaled_basis(n, modulus, constant, centre, radius, dimension, u, v)
        reduced, transform = basis.lll(transform=True)
        assert transform * basis == reduced
        for row in reduced.tolist():
            if dimension * sum(entry**2 for entry in row) >= (lower**u * threshold**v)**2:
                continue
            assert all(entry % radius**j == 0 for j, entry in enumerate(row))
            polynomial = fmpz_poly([entry // radius**j for j, entry in enumerate(row)])
            for root, _ in polynomial.roots():
                offset = int(root)
                divisor = centre + offset
                if abs(offset) > radius or not (1 < divisor < n) or n % divisor:
                    continue
                quotient = n // divisor
                gap, midpoint = (quotient - divisor) // 2, (quotient + divisor) // 2
                support = gcd(modulus, divisor**2 - constant)
                assert support == gcd(modulus, gap * midpoint)
                if support < threshold:
                    continue
                print(f"{n} = {divisor} * {quotient}")
                print(f"B={modulus}, c0={constant}, G={support}, offset={offset}")
                print(f"threshold={threshold}, LLL calls={calls}")
                return
    raise AssertionError("No certified root in the public window")


if __name__ == "__main__":
    replay()
