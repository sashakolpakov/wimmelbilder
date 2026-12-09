"""Bounded checks and an O(N)-work theta-coefficient baseline, not quarter-L.

The coefficient evaluators use no factorization. The verification oracle
uses direct divisibility only on the bounded diagnostic range.
"""

from collections import defaultdict
from itertools import permutations, product
from math import isqrt
import json


def chi2(n):
    return 0 if n % 2 == 0 else (1 if n % 8 in (1, 7) else -1)


def pair_counts(limit, second_weight, signed_first=False, signed_second=False):
    """Count a^2+second_weight*b^2, including signs and zero coordinates."""
    out = [0] * (limit + 1)
    visits = 0
    for a in range(isqrt(limit) + 1):
        wa = (1 if a == 0 else 2) * (-1 if signed_first and a % 2 else 1)
        for b in range(isqrt((limit - a * a) // second_weight) + 1):
            wb = (1 if b == 0 else 2) * (-1 if signed_second and b % 2 else 1)
            out[a * a + second_weight * b * b] += wa * wb
            visits += 1
    return out, visits


def theta_coefficients(n):
    """Exact r_Q(n), signed F(n); Theta(n) pair visits and memory."""
    a, av = pair_counts(n, 1)
    b, bv = pair_counts(n, 2)
    c, cv = pair_counts(n, 1, signed_second=True)
    d, dv = pair_counts(n, 2, signed_first=True)
    return {
        "r_Q": sum(a[j] * b[n - j] for j in range(n + 1)),
        "F": sum(c[j] * d[n - j] for j in range(n + 1)),
        "pair_visits": av + bv + cv + dv,
    }


def direct_divisor_sums(n):
    ds = []
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            ds.append(d)
            if d * d != n:
                ds.append(n // d)
    return sum(chi2(d) * d for d in ds), sum(chi2(n // d) * d for d in ds)


def generic_orbits(n):
    out = []
    for a in range(1, isqrt(n) + 1):
        for b in range(a + 1, isqrt(n) + 1):
            for c in range(b + 1, isqrt(n) + 1):
                rem = n - a * a - b * b - c * c
                if rem > 0 and rem % 2 == 0 and isqrt(rem // 2) ** 2 == rem // 2:
                    out.append((a, b, c, isqrt(rem // 2)))
    return out


def verify(limit=1000):
    a, _ = pair_counts(limit, 1)
    b, _ = pair_counts(limit, 2)
    c, _ = pair_counts(limit, 1, signed_second=True)
    d, _ = pair_counts(limit, 2, signed_first=True)
    for n in range(1, limit + 1):
        rq = sum(a[j] * b[n - j] for j in range(n + 1))
        f = sum(c[j] * d[n - j] for j in range(n + 1))
        sn, tn = direct_divisor_sums(n)
        assert rq == -2 * sn + 8 * tn, (n, rq, sn, tn)
        assert f == -2 * sn, (n, f, sn)

    bins64 = defaultdict(set)
    bins32 = defaultdict(set)
    pairs = 0
    for r in range(1, 64, 2):
        if chi2(r) != 1:
            continue
        for s in range(1, 64, 2):
            if chi2(s) != -1:
                continue
            n, sn = r * s, (1 + r) * (1 - s)
            bins64[n % 64, sn % 64].add(r % 16)
            bins32[n % 32, sn % 32].add(r % 16)
            pairs += 1
    assert all(len(v) == 1 for v in bins64.values())
    assert all(len(v) == 1 for (n, _), v in bins32.items() if n % 8 == 5)
    bad32 = sum(len(v) > 1 for (n, _), v in bins32.items() if n % 8 == 3)
    assert bad32 > 0
    generic51 = generic_orbits(51)
    assert generic51 == [(2, 3, 6, 1)]
    orbit51 = {
        tuple(v * sign for v, sign in zip(perm + (1,), signs))
        for perm in permutations((2, 3, 6))
        for signs in product((-1, 1), repeat=4)
    }
    unsigned51 = len(orbit51)
    signed51 = sum(-1 if (x[1] + x[2]) % 2 else 1 for x in orbit51)
    assert unsigned51 == 96 and signed51 == -32
    return {
        "theta_identities_checked_through": limit,
        "selected_residue_pairs_checked_mod64": pairs,
        "ambiguous_mod32_bins_on_N_3_mod8": bad32,
        "N51": theta_coefficients(51),
        "N51_generic_orbits": generic51,
        "N51_generic_unsigned_contribution": unsigned51,
        "N51_generic_signed_contribution": signed51,
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
