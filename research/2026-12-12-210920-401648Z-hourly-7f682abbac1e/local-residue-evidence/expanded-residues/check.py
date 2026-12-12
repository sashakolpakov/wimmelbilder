"""Literal Laurent expansions in disclosed native fields; not an extractor."""
from math import gcd
import json
from flint import nmod_poly, fq_default_ctx, fq_default_poly_ctx, fmpz_mod_poly_ctx


def valuation(poly):
    for i, c in enumerate(poly):
        if c != 0:
            return i
    raise ValueError("zero polynomial")


def residue_from_translated_polynomials(num, den, ctor):
    v = valuation(den)
    w = valuation(num)
    if v == 0:
        return num[0] * 0, v, w
    tail = ctor(list(den)[v:])
    inverse = tail.inverse_series_trunc(v)
    answer = (num.truncate(v) * inverse).truncate(v)[v - 1]
    return answer, v, w


def translated_geometric_integer(n, p):
    """S_n(1+Z) from integer binomial coefficients, including the leading zeros."""
    b = 1
    out = []
    for k in range(1, n + 1):
        b = b * (n - k + 1) // k
        out.append(b % p)
    return nmod_poly(out, p)


def chi(a, p):
    t = pow(a, (p - 1) // 2, p)
    assert t in (1, p - 1)
    return 1 if t == 1 else -1


primary = []
primary_cases = 0
for p, es, us in [(3, [1, 2, 3], [1, 5, 7]),
                   (5, [1, 2, 3], [1, 3, 7]),
                   (7, [1, 2, 3], [1, 3, 5]),
                   (11, [1, 2], [1, 3, 5]),
                   (13, [1, 2], [1, 3])]:
    for e in es:
        for u in us:
            assert u % p
            n = p ** e * u
            ctor = lambda a, p=p: nmod_poly(a, p)
            T = ctor([1, 1])
            S = translated_geometric_integer(n, p)
            numerator_core = T ** (n - 1)
            records = []
            for a in range(2, p):
                numerator = numerator_core * (T + a)
                denominator = S * (T * T - a)
                observed, v, w = residue_from_translated_polynomials(numerator, denominator, ctor)
                observed = int(observed)
                expected = (1 - chi(a, p) ** e) * pow(u, -1, p) % p
                assert v == p ** e - 1
                assert observed == expected
                assert n * (1 - a) != 0  # literal characteristic-zero denominator at 1
                records.append({"a": a, "chi": chi(a, p), "denominator_order": v,
                                "numerator_order": w, "pole_order": v - w,
                                "literal_residue": observed, "closed_formula": expected,
                                "characteristic_zero_residue_at_1": 0})
                primary_cases += 1
            primary.append({"p_reference": p, "e_reference": e, "u_reference": u,
                            "n": n, "a_cases": records})


def enc(v):
    return [int(c) for c in v.to_list()]


secondary = []
finite_root_count = 0
coalescence_count = 0
quadratic_formula_count = 0
for p, e, u in [(5, 1, 3), (5, 2, 3), (7, 1, 3), (7, 2, 3),
                (11, 1, 3), (11, 2, 3), (11, 1, 5), (11, 2, 5)]:
    n = p ** e * u
    nonresidue = next(a for a in range(2, p) if chi(a, p) == -1)
    K = fq_default_ctx(modulus=fmpz_mod_poly_ctx(p)([-nonresidue, 0, 1]), var="b")
    Q = fq_default_poly_ctx(K)
    z = Q([0, 1])
    S = Q([1] * n)
    beta = K.gen()
    elements = [K(i) + K(j) * beta for i in range(p) for j in range(p)]
    assert (p * p - 1) % u == 0
    for a in range(2, p):
        roots = [t for t in elements if S(t) * (t * t - a) == 0]
        rows = []
        total = K.zero()
        quadratic_total = K.zero()
        unity_total = K.zero()
        for t in roots:
            T = z + t
            numerator = T ** (n - 1) * (T + a)
            denominator = S.compose(T) * (T * T - a)
            res, v, w = residue_from_translated_polynomials(numerator, denominator, Q)
            total += res
            is_quadratic = t * t == a
            is_unity = t ** u == 1
            if is_quadratic:
                quadratic_total += res
            if is_unity:
                unity_total += res
            if is_quadratic and is_unity:
                coalescence_count += 1
            if t == 1:
                expected = (1 - chi(a, p) ** e) * pow(u, -1, p) % p
                assert res == expected
            rows.append({"root": enc(t), "residue": enc(res), "denominator_order": v,
                         "numerator_order": w, "unity_root": is_unity,
                         "quadratic_root": is_quadratic})
            finite_root_count += 1
        assert total == 1
        entry = {"p_reference": p, "e_reference": e, "u_reference": u, "n": n, "a": a,
                 "quadratic_field_nonresidue": nonresidue, "finite_poles": rows,
                 "finite_residue_sum": enc(total), "infinity_residue": p - 1}
        if pow(a, n, p) != 1:
            expected_quad = (a - 1) * pow(a, (n - 1) // 2, p) * pow(pow(a, n, p) - 1, -1, p) % p
            assert quadratic_total == expected_quad
            assert unity_total == (1 - expected_quad) % p
            entry["separated_quadratic_formula"] = expected_quad
            entry["all_unity_residue_sum"] = enc(unity_total)
            quadratic_formula_count += 1
        else:
            entry["separated_quadratic_formula"] = "not applied: coalescing roots"
        secondary.append(entry)


public_scans = []
for n in [15, 35, 45, 63, 75, 77, 99, 125, 175, 343]:
    c = 1
    first = None
    for k in range(1, n):
        c = c * (n - k + 1) // k
        if c % n:
            first = {"index": k, "coefficient_mod_n": c % n, "gcd": gcd(c, n)}
            assert 1 < first["gcd"] < n
            break
    public_scans.append({"n": n, "first_nonzero_interior_coefficient": first})

print(json.dumps({"status": "PASS", "scope": "Literal known-field Laurent expansion; no native-residue acquisition algorithm.",
                  "primary": primary, "secondary": secondary, "public_coefficient_scans": public_scans,
                  "totals": {"primary_indices": len(primary), "primary_parameter_cases": primary_cases,
                             "secondary_parameter_cases": len(secondary), "finite_poles_expanded": finite_root_count,
                             "coalescing_roots_retained": coalescence_count,
                             "separated_quadratic_formula_checks": quadratic_formula_count,
                             "public_coefficient_scans": len(public_scans)}}, sort_keys=True, indent=2))
