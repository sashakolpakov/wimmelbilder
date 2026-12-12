"""Finite checks for the scalar and overlapping elliptic complement products.

Run with Python 3.8+ (standard library). Counts, lift tests and correction
identities use integers or rationals. Character maxima are also displayed
from a floating-point DFT and checked against the analytic bounds.
"""

import cmath
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, pi, sqrt


def square_units(modulus):
    return {x * x % modulus for x in range(1, modulus) if gcd(x, modulus) == 1}


def scalar_support(modulus):
    squares = square_units(modulus)
    return sorted(u for u in squares if (1 - u) % modulus in squares)


def ordered_block(modulus, prime):
    support = scalar_support(modulus)
    return Counter(
        (a * b % modulus, (1 - a) * (1 - b) % modulus)
        for a in support
        for b in support
        if (a - b) % prime
    )


def triple_block(modulus, prime):
    support = scalar_support(modulus)
    return Counter(
        (a * b % modulus, (1 - a) * (1 - b) % modulus, w)
        for a in support
        for b in support
        if (a - b) % prime
        for w in support
        if (w - 1 + a) % prime
    )


def lift_check(p, exponent):
    modulus = p**exponent
    lifts = modulus // p
    support_p = scalar_support(p)
    support = scalar_support(modulus)
    assert Counter(a % p for a in support) == {a: lifts for a in support_p}
    base = ordered_block(p, p)
    lifted = ordered_block(modulus, p)
    # The two preimages at each admissible endpoint are the two orderings.
    assert set(base.values()) == set(lifted.values()) == {2}
    assert Counter((a % p, b % p) for a, b in lifted) == {h: lifts**2 for h in base}
    return {
        "prime": p,
        "exponent": exponent,
        "scalar_support": len(support),
        "base_endpoint_count": len(base),
        "endpoint_count": len(lifted),
        "lifts_per_base_endpoint": lifts**2,
        "ordered_preimages_per_endpoint": 2,
    }


def record_orbits(p, exponent):
    m = p**exponent
    units = [x for x in range(1, m) if x % p]
    square_roots = defaultdict(list)
    for y in units:
        square_roots[y * y % m].append(y)
    circle = [(x, y) for x in units for y in square_roots[(1 - x * x) % m]]
    by_public = defaultdict(set)
    scalar = Counter()
    for x, y in circle:
        x_inverse = pow(x, -1, m)
        for x1, z in circle:
            if (x * x - x1 * x1) % p == 0:
                continue
            c = x1 * x_inverse % m
            u, v = c * c * x * x % m, c * c * x * y * z % m
            assert (v * v - u * (u - 1) * (u - c * c)) % m == 0
            by_public[(c, u, v)].add((x, y, z))
            scalar[y * y % m] += 1
    assert set(scalar) == set(scalar_support(m)) and len(set(scalar.values())) == 1
    for orbit in by_public.values():
        x, y, z = next(iter(orbit))
        expected = {
            (sx * x % m, sy * y % m, sx * sy * z % m)
            for sx, sy in product((1, -1), repeat=2)
        }
        assert orbit == expected
        assert sum(xx == x for xx, _, _ in orbit) == 2
    public, orbit = min(by_public.items())
    receipt = {
        "prime": p,
        "exponent": exponent,
        "modulus": m,
        "accepted_records": sum(scalar.values()),
        "public_c_and_signed_point": len(by_public),
        "hidden_lifts_per_point": 4,
        "hidden_lifts_after_publishing_x": 2,
        "records_per_scalar": min(scalar.values()),
    }
    return receipt, public, sorted(orbit)


def crt(a, b, m, n):
    return (a + m * ((b - a) * pow(m, -1, n) % n)) % (m * n)


def sign_checks():
    # Check every public fiber at each site and one composite public fiber.
    small, public1, orbit1 = record_orbits(11, 2)
    other, public2, orbit2 = record_orbits(17, 1)
    m, n = small["modulus"], other["modulus"]
    M = m * n
    public = [crt(a, b, m, n) for a, b in zip(public1, public2)]
    orbit = [
        tuple(crt(a, b, m, n) for a, b in zip(left, right))
        for left, right in product(orbit1, orbit2)
    ]
    assert len(set(orbit)) == 16 and len({(x, y) for x, y, _ in orbit}) == 16
    c, u, v = public
    for x, y, z in orbit:
        assert (x * x + y * y - 1) % M == ((c * x) ** 2 + z * z - 1) % M == 0
        assert (c * c * x * x - u) % M == (c * c * x * y * z - v) % M == 0
    assert set(Counter(x for x, _, _ in orbit).values()) == {4}
    x_values = {x for x, _, _ in orbit}
    y_values = {y for _, y, _ in orbit}
    assert set(product(x_values, y_values)) == {(x, y) for x, y, _ in orbit}
    # Each of two independent rows can be sign-rotated. Reuse their public
    # coordinates here: sign rank is independent of all address values.
    triple = Counter(
        (X1 * X2 % M, Y1 * Y2 % M, Z1) for X1, Y1, Z1 in orbit for X2, Y2, _ in orbit
    )
    full_z = {
        (X1 * X2 * Y1 * Y2 * Z1 * Z2) % M
        for X1, Y1, Z1 in orbit
        for X2, Y2, Z2 in orbit
    }
    assert len(triple) == 64 and set(triple.values()) == {4} and len(full_z) == 1
    return {
        "local": [small, other],
        "crt_modulus": M,
        "public_c_u_v": public,
        "triple_sign_outcomes": len(triple),
        "multiplicity_per_triple": 4,
        "product_with_both_z_coordinates": sorted(full_z),
        "hidden_root_pairs": len(orbit),
        "x_roots": sorted(x_values),
        "y_roots": sorted(y_values),
        "hidden_y_per_published_x": 4,
    }


def exponent_table(p):
    squares = square_units(p)
    for base in sorted(squares):
        value = 1
        table = {}
        while value not in table:
            table[value] = len(table)
            value = value * base % p
        if set(table) == squares:
            return table
    raise AssertionError("missing generator")


def convolve(kernel, dimension, q, count):
    dist = {(0,) * dimension: 1}
    for _ in range(count):
        out = Counter()
        for h, size in dist.items():
            for u, weight in kernel.items():
                key = tuple((x + y) % q for x, y in zip(h, u))
                out[key] += size * weight
        dist = out
    return dist


def haar_check(p, dim, k, ticket_power):
    table = exponent_table(p)
    q = len(table)
    if dim == 1:
        raw = Counter({(table[u],): 1 for u in scalar_support(p)})
    elif dim == 2:
        raw = Counter(
            {(table[h], table[j]): v for (h, j), v in ordered_block(p, p).items()}
        )
    elif dim == 3:
        raw = Counter(
            {
                (table[h], table[j], table[w]): v
                for (h, j, w), v in triple_block(p, p).items()
            }
        )
    else:
        raise ValueError("supported dimensions are 1, 2 and 3")
    mass = sum(raw.values())
    dist = convolve(raw, dim, q, k)
    group = q**dim
    assert sum(dist.values()) == mass**k
    zero = (0,) * dim
    chars = [cmath.exp(2j * pi * j / q) for j in range(q)]
    max_fourier = max(
        abs(
            sum(
                weight * chars[sum(x * y for x, y in zip(key, frequency)) % q]
                for key, weight in raw.items()
            )
        )
        / mass
        for frequency in product(range(q), repeat=dim)
        if frequency != zero
    )
    n = len(scalar_support(p))
    pair_bound = (16 * p / (p - 5) ** 2 * n + 1) / (n - 1)
    scalar_bound = 3 / sqrt(p) if p >= 29 else min(1, (2 * sqrt(p) + 2) / (p - 5))
    bound = scalar_bound if dim == 1 else min(1, pair_bound)
    if dim == 3:
        bound = min(1, max(pair_bound, (n * scalar_bound + 1) / (n - 1)))
    assert max_fourier <= bound + 1e-12
    histogram = Counter(dist.values())
    if len(dist) < group:
        histogram[0] = group - len(dist)
    discrepancy = max(Fraction(abs(group * v - mass**k), mass**k) for v in histogram)
    alpha = Fraction(1, p**ticket_power)
    correction_checked = False
    if len(dist) == group and discrepancy <= alpha / 4:
        target = (1 - alpha / 2) / group
        for v in dist.values():
            mu = Fraction(v, mass**k)
            accept = target / mu
            assert 0 <= (1 - accept) / alpha <= 1 and mu * accept == target
        correction_checked = True
    return {
        "prime": p,
        "dimension": dim,
        "convolutions": k,
        "ticket_exponent": ticket_power,
        "group_size": group,
        "number_of_outcomes": len(dist),
        "raw_total": mass,
        "count_min": min(histogram),
        "count_max": max(histogram),
        "number_of_distinct_counts": len(histogram),
        "short_histogram": dict(sorted(histogram.items())) if k <= 2 else None,
        "fourier_max_numerical": round(max_fourier, 12),
        "fourier_bound_numerical": round(bound, 12),
        "max_relative_haar_error_exact": str(discrepancy),
        "exact_ticket_correction_checked": correction_checked,
    }


def large_prime_modes(p):
    table = exponent_table(p)
    q = len(table)
    support = scalar_support(p)
    n = len(support)
    chars = [cmath.exp(2j * pi * j / q) for j in range(q)]
    report = []
    for h, k, l in (
        (1, 0, 0),
        (0, 2, 0),
        (1, 2, 0),
        (1, 2, 3),
        (0, 0, 1),
        (q // 3, q // 3, q // 3),
    ):
        row = [chars[(h * table[a] + k * table[(1 - a) % p]) % q] for a in support]
        z = [chars[l * table[w] % q] for w in support]
        total_row, total_z = sum(row), sum(z)
        value = sum(
            v * (total_row - v) * (total_z - chars[l * table[(1 - a) % p] % q])
            for a, v in zip(support, row)
        ) / (n * (n - 1) ** 2)
        if p == 17:
            # Independently compare against the exhaustive weighted triple histogram.
            kernel = triple_block(p, p)
            empirical = sum(
                count * chars[(h * table[u] + k * table[v] + l * table[w]) % q]
                for (u, v, w), count in kernel.items()
            ) / sum(kernel.values())
            assert abs(empirical - value) < 1e-12
        if p > 4096:
            assert abs(value) < p ** (-0.25)
        report.append(
            {"frequency": [h, k, l], "absolute_value_numerical": round(abs(value), 12)}
        )
    return {"prime": p, "number_of_rows": n, "selected_modes": report}


def shortest(h, modulus):
    left, right = (modulus, 0), (h, 1)

    def length(v):
        return v[0] ** 2 + v[1] ** 2

    while True:
        if length(right) < length(left):
            left, right = right, left
        dot = left[0] * right[0] + left[1] * right[1]
        norm = length(left)
        if 2 * abs(dot) <= norm:
            return left if left[1] >= 0 else tuple(-x for x in left)
        multiplier = (2 * dot + norm) // (2 * norm)
        right = tuple(x - multiplier * y for x, y in zip(right, left))


def test_prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def prime_squareclasses(p, q, cap):
    assert p != q and test_prime(p) and test_prime(q)
    return {
        a: (pow(a, (p - 1) // 2, p), pow(a, (q - 1) // 2, q))
        for a in range(cap // 2 + 1, cap + 1)
        if a % 8 == 3 and gcd(a, p * q) == 1 and test_prime(a)
    }


def prime_readout(p, e, q):
    # The known fixture primes classify hits. Lattice reconstruction gets only H and N.
    modulus = p**e * q
    cap = isqrt(modulus) // 4
    profile = prime_squareclasses(p, q, cap)
    labels = sorted(profile)
    occupied = set()
    for i, a in enumerate(labels):
        for b in labels[i + 1 :]:
            if profile[a] == profile[b]:
                h = a * pow(b, -1, modulus) % modulus
                assert h not in occupied and shortest(h, modulus) == (a, b)
                occupied.add(h)
    cells = sorted(Counter(profile.values()).values())
    assert len(occupied) == sum(n * (n - 1) // 2 for n in cells)
    assert occupied
    return {
        "modulus": modulus,
        "prime_p": p,
        "exponent": e,
        "prime_q": q,
        "height": cap,
        "prime_labels": len(labels),
        "squareclass_populations": cells,
        "eligible_pairs": len(occupied),
        "distinct_reconstructed_addresses": len(occupied),
    }


def star_competitors(p, q, cap):
    # For each eligible prime tuple, check all other INTEGER denominators in the box.
    # With cap < N this determines the competing numerator coordinates uniquely.
    modulus = p * q
    lower = cap // 2 + 1
    profile = prime_squareclasses(p, q, cap)
    labels = sorted(profile)
    isolated = eligible = 0
    for b in labels:
        inverse = pow(b, -1, modulus)
        candidates = {}
        for a in labels:
            if a != b and profile[a] == profile[b]:
                h = a * inverse % modulus
                candidates[a] = {
                    other
                    for other in range(lower, cap + 1)
                    if other != b and lower <= h * other % modulus <= cap
                }
        for a, choices in candidates.items():
            for other_a, other_choices in candidates.items():
                if a != other_a:
                    eligible += 1
                    isolated += choices.isdisjoint(other_choices)
    assert isolated and eligible >= isolated
    return {
        "modulus": modulus,
        "cap": cap,
        "prime_labels": len(labels),
        "eligible_ordered_stars": eligible,
        "unique_among_all_integer_box_witnesses": isolated,
    }


def main():
    lifted = [
        lift_check(p, e) for p, e in ((11, 2), (11, 3), (13, 2), (17, 2), (53, 2))
    ]
    scalar = [haar_check(p, 1, 24, 4) for p in (13, 53)]
    joint = [
        haar_check(p, 2, k, 8 if k == 52 else 4)
        for p, k in ((11, 2), (53, 2), (53, 12), (53, 24), (53, 52))
    ]
    assert scalar[0]["number_of_outcomes"] == 3 and joint[0]["number_of_outcomes"] == 1
    assert (
        scalar[-1]["exact_ticket_correction_checked"]
        and joint[-1]["exact_ticket_correction_checked"]
    )
    base = triple_block(11, 11)
    expanded = triple_block(121, 11)
    for endpoint in expanded:
        reduced = tuple(u % 11 for u in endpoint)
        assert expanded[endpoint] == base[reduced]
    assert Counter(tuple(u % 11 for u in key) for key in expanded) == {
        t: 11**3 for t in base
    }
    triple_lifts = {
        "modulus": 121,
        "base_endpoints": len(base),
        "expanded_endpoints": len(expanded),
        "lifts_per_base_endpoint": 11**3,
    }
    print(
        json.dumps(
            {
                "lift_checks": lifted,
                "root_signs": sign_checks(),
                "scalar": scalar,
                "joint": joint,
                "triple_lifts": triple_lifts,
                "triple_histogram": haar_check(17, 3, 52, 8),
                "coefficient_spot_checks": [large_prime_modes(p) for p in (17, 4099)],
                "prime_pair_readouts": [prime_readout(1009, e, 1013) for e in (1, 2)],
                "two_edge_star_checks": [
                    star_competitors(4099, 4111, 5000),
                    star_competitors(1009, 1013, 8100),
                ],
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
