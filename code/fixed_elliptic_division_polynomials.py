"""Division polynomials for the fixed rational point on V² = U(U−1)(U−36)."""
from fractions import Fraction
from functools import cache


@cache
def psi_at(mod):
    """Return the division-polynomial evaluator at the fixed seed, modulo a good modulus."""
    a = Fraction(144, 145) ** 2
    b = Fraction(36 * 24 * 143 * 17, 145 ** 3)
    x = a.numerator * pow(a.denominator, -1, mod) % mod
    y = b.numerator * pow(b.denominator, -1, mod) % mod
    b2 = -148
    b4 = 72
    b6 = 0
    b8 = -(36 ** 2)
    inv = pow(2 * y, -1, mod)

    @cache
    def val(k):
        if k == 0:
            return 0
        if k == 1:
            return 1
        if k == 2:
            return 2 * y % mod
        if k == 3:
            return (3 * x ** 4 + b2 * x ** 3 + 3 * b4 * x ** 2 + 3 * b6 * x + b8) % mod
        if k == 4:
            return 2 * y * (2 * x ** 6 + b2 * x ** 5 + 5 * b4 * x ** 4 + 10 * b6 * x ** 3 + 10 * b8 * x ** 2 + (b2 * b8 - b4 * b6) * x + (b4 * b8 - b6 * b6)) % mod
        m = k // 2
        if k % 2:
            return (val(m + 2) * val(m) ** 3 - val(m - 1) * val(m + 1) ** 3) % mod
        return val(m) * inv * (val(m + 2) * val(m - 1) ** 2 - val(m - 2) * val(m + 1) ** 2) % mod
    return val
