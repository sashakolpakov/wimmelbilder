"""Registered independent direct-period and exact ticket checks."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd, isqrt, lcm
import json
import random

from quantile_residues import cell_mass, proposal_coin, sample


def least(n):
    return next((d for d in range(2, isqrt(n) + 1) if not n % d), n)


def lower(modulus, t):
    return max(d for d in range(1, t + 1) if modulus % d == 0)


def rank_atoms(n):
    lo1, lo3 = lower(n, n - 1), lower(3 * n, n - 1)
    lengths = n - lo1, n - lo3
    den = lcm(*lengths)
    cuts = sorted(set(range(0, den + 1, den // lengths[0])) |
                  set(range(0, den + 1, den // lengths[1])))
    atoms = [(lo1 + a * lengths[0] // den, lo3 + a * lengths[1] // den, b - a)
             for a, b in zip(cuts, cuts[1:])]
    return (lo1, lo3), den, atoms


def reference_coin(probability, prefix, scale, rng):
    left = Q(prefix, scale)
    right = Q(prefix + 1, scale)
    if probability <= left:
        return False
    if probability >= right:
        return True
    sub = (probability - left) / (right - left)
    return rng.randrange(sub.denominator) < sub.numerator


def main():
    counts, stats = Counter(), Counter()
    moduli = (1, 2, 3, 4, 5, 7, 8, 9, 12, 16)
    rough_p = set()
    min_rel, max_rel = Q(10**5), Q()
    for n in range(2, 250):
        p = least(n)
        end, den, atoms = rank_atoms(n)
        other = p if p >= 5 else next(u for u in range(4, 10) if not (3 * n) % u)
        assert end == (n // p, 3 * n // other)
        counts["endpoint_pairs"] += 1
        for m in moduli:
            ref = Counter()
            for x1, x3, w in atoms:
                ref[x1 % m, x3 % m] += w
            assert sum(ref.values()) == den
            counts["direct_tables"] += 1
            if p == n or p < 5:
                continue
            rough_p.add(p)
            q = n // p
            bound = Q(2 * m, q) + Q(6 * m, p - 1) + Q(6 * m * m, q * (p - 1))
            total = Q()
            for a in range(m):
                for b in range(m):
                    got = cell_mass(n, p, m, a, b)
                    assert got == Q(ref[a, b], den)
                    rel = m * m * got
                    assert abs(rel - 1) <= bound
                    total += got
                    counts["closed_form_cells"] += 1
                    if m <= p:
                        min_rel, max_rel = min(min_rel, rel), max(max_rel, rel)
            assert total == 1
    for p in sorted(rough_p):
        P = p - 1
        for v in (Q(0), Q(1, 7), Q(1, 2), Q(6, 7)):
            ds = [((P - 2) * v - 2 * k) // P for k in range(P)]
            assert all(d in (-2, -1, 0) for d in ds)
            assert sum(d % 2 == 0 for d in ds) == P // 2
            for k in range(P):
                assert (ds[k] - ds[(k + P // 2) % P]) % 2 == 1
                counts["slab_partner_checks"] += 1
    rng = random.Random(20261212)
    draws = []
    fixtures = (35, 77, 6059, 10403, 47053, 101 * 10007, 1009 * 1013, 14, 27, 101)
    for n in fixtures:
        for m in (1, 2, 3, 4, 8, 9):
            for _ in range(24):
                x, y = sample(n, m, rng, stats=stats)
                assert 0 <= x < m and 0 <= y < m
                p = least(n)
                if p >= 5 and p != n:
                    assert cell_mass(n, p, m, x, y) > 0
                draws.append((n, m, x, y))
    for n, m, p0 in ((101 * 10007, 2, 100), (1009 * 1013, 8, 980)):
        p = least(n)
        scale = 1 << (2 * n.bit_length() + 4)
        half = scale // 2
        guard = (10 * m * scale) // p0
        for _ in range(40):
            cell = (rng.randrange(m), rng.randrange(m))
            prob = m * m * cell_mass(n, p, m, *cell) / 2
            midpoint = int(prob * scale)
            for z in (half - guard - 2, half - guard, half + guard - 1, half + guard + 2,
                      rng.randrange(scale), midpoint):
                for lb in (None, p0):
                    shadow = random.Random()
                    shadow.setstate(rng.getstate())
                    got = proposal_coin(n, m, cell, z, scale, rng, lb, least, stats)
                    want = reference_coin(prob, z, scale, shadow)
                    assert got == want
                    counts["same_prefix_coins"] += 1
        for _ in range(32):
            a, b = sample(n, m, rng, lower=p0, factor_backend=least, stats=stats)
            draws.append((n, m, a, b))
            counts["promised_draws"] += 1
    assert all(stats[k] > 0 for k in ("direct_known", "bare_reference_coin", "bare_open_coin",
                                       "promised_reference_coin", "promised_open_coin"))
    print(json.dumps({
        "counts": dict(counts), "entry_counts": dict(stats), "seed": 20261212,
        "output_draws": len(draws), "min_and_max_relative_cell_mass_m_le_p":
        [str(min_rel), str(max_rel)],
        "draw_digest": sha256(json.dumps(draws, separators=(",", ":")).encode()).hexdigest(),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
