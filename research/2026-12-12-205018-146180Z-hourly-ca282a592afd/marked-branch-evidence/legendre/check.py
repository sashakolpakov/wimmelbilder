"""Exact known-field Legendre grades; no bare-composite extractor.

Requires python-flint. The characteristic supplied below is reference data.
"""
import hashlib
import itertools
import json

from flint import fq_default_ctx, fq_default_poly_ctx, fq_default_poly, fmpz_mod_poly_ctx


class Rational:
    """Reduced rational function over the current, explicitly known field."""
    def __init__(self, a, b=None):
        self.a = a if isinstance(a, fq_default_poly) else POLY([a])
        self.b = b if isinstance(b, fq_default_poly) else POLY([1 if b is None else b])
        assert self.b
        g = self.a.gcd(self.b)
        self.a, self.b = self.a // g, self.b // g
        inv = self.b.leading_coefficient() ** -1
        self.a, self.b = self.a * inv, self.b * inv

    def __add__(self, other):
        other = rat(other)
        return Rational(self.a * other.b + other.a * self.b, self.b * other.b)

    __radd__ = __add__

    def __neg__(self):
        return Rational(-self.a, self.b)

    def __sub__(self, other):
        return self + -rat(other)

    def __rsub__(self, other):
        return rat(other) + -self

    def __mul__(self, other):
        other = rat(other)
        return Rational(self.a * other.a, self.b * other.b)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = rat(other)
        return Rational(self.a * other.b, self.b * other.a)

    def __pow__(self, exponent):
        return Rational(self.a ** exponent, self.b ** exponent)

    def __eq__(self, other):
        other = rat(other)
        return self.a == other.a and self.b == other.b

    def value(self, t):
        assert self.b(t) != 0, "value is a pole"
        return self.a(t) / self.b(t)

    def degree(self):
        return max(self.a.degree(), self.b.degree())


def rat(v):
    return v if isinstance(v, Rational) else Rational(v)


def evaluate_poly_at_rational(a, w):
    ans = rat(0)
    for c in reversed(list(a)):
        ans = ans * w + c
    return ans


def compose(a, w):
    return evaluate_poly_at_rational(a.a, w) / evaluate_poly_at_rational(a.b, w)


def ladder(n):
    """Public integer-index rational circuit, no use of p in its branches."""
    assert n >= 1
    X, H, C = x, rat(1), rat(0)
    for bit in bin(n)[3:]:
        S = (3 * X ** 2 - 2 * (1 + lam) * X + lam) / (2 * f * H)
        XX = f * S ** 2 + (1 + lam) - 2 * X
        X, H, C = XX, -H + S * (X - XX), 2 * C + S
        if bit == "1":
            S = (H - 1) / (X - x)
            XX = f * S ** 2 + (1 + lam) - X - x
            X, H, C = XX, -H + S * (X - XX), C + S
    return X, H, C


def deflate_exponents(a, p):
    """Known-characteristic reference operation, not native acquisition."""
    for v in (a.a, a.b):
        assert all(c == 0 or i % p == 0 for i, c in enumerate(v))
    return Rational(POLY([a.a[i] for i in range(0, a.a.degree() + 1, p)]),
                    POLY([a.b[i] for i in range(0, a.b.degree() + 1, p)]))


def encoded(a):
    return [int(c) for c in a.to_list()]


def polynomial_hash(a):
    b = json.dumps([encoded(c) for c in a], separators=(",", ":")).encode()
    return hashlib.sha256(b).hexdigest()


def fiber(U, V, t):
    a = U.a - U.value(t) * U.b
    b = V.a - V.value(t) * V.b
    return a.gcd(b)


def field_elements(p, degree):
    alpha = FIELD.gen()
    return [sum((FIELD(c) * alpha ** j for j, c in enumerate(cs)), FIELD.zero())
            for cs in itertools.product(range(p), repeat=degree)]


def fixture(p, n, extension):
    global FIELD, POLY, x, lam, f
    degree = 2 if extension else 1
    nonresidue = 2 if p == 5 else 3
    if extension:
        modulus = fmpz_mod_poly_ctx(p)([-nonresidue, 0, 1])
        FIELD = fq_default_ctx(modulus=modulus, var="a")
    else:
        FIELD = fq_default_ctx(p, 1, var="a")
    POLY = fq_default_poly_ctx(FIELD)
    lam = FIELD.gen() if extension else FIELD(2)
    x = Rational(POLY([0, 1]))
    f = x * (x - 1) * (x - lam)
    F, H, C = ladder(n)
    G = f * H * C
    Xm, _, _ = ladder(n // p)
    W = Xm ** p
    Fp, Hp, Cp = ladder(p)
    U = deflate_exponents(Fp, p)
    V = deflate_exponents(f * Hp * Cp, p)
    assert compose(U, W) == F
    assert compose(V, W) == G
    assert (F.degree(), G.degree(), W.degree()) == (n * n, 2 * n * n, n * n // p)
    assert W.value(FIELD(0)) == 0 and W.value(FIELD(1)) == 1
    assert W.value(lam) == lam ** p
    assert W.a.degree() > W.b.degree()
    assert F.value(lam) == lam and G.value(lam) == 0
    if extension:
        assert lam ** p != lam

    common_zero = F.a.gcd(G.a)
    assert common_zero % W.a == 0
    assert common_zero.degree() > W.a.degree()
    outer_zero = fiber(U, V, FIELD(0))
    if not extension and p == 5:
        assert outer_zero == POLY([0, 3, 2, 1])
        assert outer_zero.gcd(outer_zero.derivative()).degree() == 0
    if not extension and p == 7:
        assert outer_zero == POLY([0, 0, 0, 0, 1])
    remaining = outer_zero
    zero_roots = []
    elements = field_elements(p, degree)
    for t in elements:
        linear = POLY([-t, 1])
        multiplicity = 0
        while remaining and remaining % linear == 0:
            remaining //= linear
            multiplicity += 1
        if multiplicity:
            zero_roots.append({"point": encoded(t), "multiplicity": multiplicity})

    histogram = {}
    first_regular = None
    poles = 0
    for t in elements:
        if U.b(t) == 0 or V.b(t) == 0:
            poles += 1
            continue
        g = fiber(U, V, t)
        d = g.degree()
        histogram[str(d)] = histogram.get(str(d), 0) + 1
        if d == 1 and first_regular is None:
            first_regular = encoded(t)
    assert first_regular is not None
    return {
        "p": p, "n": n, "field_degree": degree,
        "field_definition": f"F_{p}" if not extension else f"F_{p}[a]/(a^2-{nonresidue})",
        "lambda": encoded(lam), "lambda_frobenius": encoded(lam ** p),
        "marked_values": {"W_0": encoded(W.value(FIELD(0))),
                          "W_1": encoded(W.value(FIELD(1))),
                          "W_lambda": encoded(W.value(lam)), "W_infinity": "infinity",
                          "F_lambda": encoded(F.value(lam)), "G_lambda": encoded(G.value(lam))},
        "degrees": {"F": F.degree(), "G": G.degree(), "W": W.degree(),
                    "outer_U": U.degree(), "outer_V": V.degree()},
        "composition_identities": "exact PASS",
        "W_polynomials": {"numerator_sha256": polynomial_hash(W.a),
                          "denominator_sha256": polynomial_hash(W.b)},
        "marked_zero_fiber_pitfall": {
            "common_output_fiber_degree": common_zero.degree(),
            "W_zero_fiber_degree": W.a.degree(),
            "strictly_excess_degree": common_zero.degree() - W.a.degree(),
            "outer_common_fiber_degree": outer_zero.degree(),
            "outer_common_fiber_coefficients": [encoded(c) for c in outer_zero],
            "outer_distinct_geometric_roots": outer_zero.degree() - outer_zero.gcd(outer_zero.derivative()).degree(),
            "outer_rational_roots_with_multiplicity": zero_roots,
            "remaining_outer_factor_degree": remaining.degree()},
        "all_outer_field_fibers": {"poles_omitted": poles, "degree_histogram": histogram,
                                   "first_degree_one_point": first_regular}}


if __name__ == "__main__":
    base = [(5, 5), (7, 7), (5, 15), (5, 25), (7, 21), (5, 35), (7, 35)]
    extension = [(5, 5), (5, 15), (5, 25), (7, 7)]
    rows = [fixture(p, n, False) for p, n in base]
    rows += [fixture(p, n, True) for p, n in extension]
    print(json.dumps({"status": "PASS", "scope": "Exact known-field forward controls; no component extraction or factoring supplier.",
                      "fixture_count": len(rows), "fixtures": rows}, sort_keys=True, indent=2))
