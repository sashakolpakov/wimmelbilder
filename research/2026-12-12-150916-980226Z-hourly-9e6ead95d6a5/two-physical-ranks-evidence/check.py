"""Exact finite receiver and comparisons with the shared-proposal coupling."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, lcm
import json
import random


def candidates(n, x1, x3):
    w1, w3 = n - x1, n - x3
    denominator = 3 * w1 - w3
    if denominator <= 0:
        return ()
    numerator = n * (w1 - w3)
    lo, rem = divmod(numerator, denominator)
    return (lo, lo + 1) if rem else (lo,)


def decode(n, x1, x3):
    return tuple(v for v in candidates(n, x1, x3) if 1 < v < n and n % v == 0)


def proposal_accepts(n, a, x):
    if not x:
        return False
    last = min(n, (a * n - 1) // x)
    return all(n % u for u in range(2, last + 1))


def factor_list(n):
    out = []
    for p in range(2, isqrt(n) + 1):
        while n % p == 0:
            n //= p
            out.append(p)
    if n > 1:
        out.append(n)
    return out


def brute_gap(modulus, t):
    divisors = {i for j in range(1, isqrt(modulus) + 1) if modulus % j == 0
                for i in (j, modulus // j)}
    return max(v for v in divisors if v <= t), min(v for v in divisors if v > t)


def sites(n, q, ticket, denominator):
    return tuple(a * q + (n - a * q) * ticket // denominator for a in (1, 3))


def main():
    counter = Counter()
    extrema = {}
    for n in list(range(25, 1002)) + [7 * 1009]:
        if gcd(n, 6) != 1:
            continue
        factors = factor_list(n)
        if len(factors) < 2:
            continue
        p = min(factors)
        q = n // p
        counter["inputs"] += 1
        counter["prime_powers"] += int(len(set(factors)) == 1)
        counter["omega_with_multiplicity_ge_3"] += int(len(factors) >= 3)
        counter["mixed_repeated_and_single_bases"] += int(
            any(factors.count(v) == 1 for v in factors) and
            any(factors.count(v) >= 2 for v in factors))
        for a in (1, 3):
            assert brute_gap(a * n, n - 1) == (a * q, n)
        den = lcm(2, n - q, n - 3 * q)
        cuts = {0, den // 2, den}
        for a in (1, 3):
            cuts.update(range(0, den, den // (n - a * q)))
        cuts = sorted(cuts)
        good = equal = 0
        for left, right in zip(cuts, cuts[1:]):
            x1, x3 = sites(n, q, left, den)
            assert (x1, x3) == sites(n, q, right - 1, den)
            output = decode(n, x1, x3)
            if left <= den // 2:
                assert q in output
                counter["checked_first_half_cells_or_boundary"] += 1
            if output:
                good += right - left
            if x1 == x3:
                equal += right - left
            counter["constant_rank_cells"] += 1
        assert 2 * good >= den and 2 * q * equal <= den
        marg1 = marg3 = 0
        for x in range(n):
            a, b = proposal_accepts(n, 1, x), proposal_accepts(n, 3, x)
            assert (a, b) == (x >= q, x >= 3 * q)
            marg1 += a
            marg3 += b
        counter["individual_proposal_decisions"] += 2 * n
        shared_equal = Fraction(marg3, marg1)
        assert shared_equal == Fraction(p - 3, p - 1)
        lower = Fraction(p - 3, p - 1) - Fraction(1, 2 * q)
        assert shared_equal - Fraction(equal, den) >= lower
        for key, value in (("decode_probability", Fraction(good, den)),
                           ("equality_separation", shared_equal - Fraction(equal, den))):
            if key not in extrema or value < extrema[key][0]:
                extrema[key] = value, n
    rng = random.Random(20261212)
    draws = []
    for n in (1009 * 1013, 101 * 10007, 5**4 * 7**2):
        q = n // min(factor_list(n))
        for _ in range(64):
            den = 1 << 96
            ticket = rng.randrange(den)
            x1, x3 = sites(n, q, ticket, den)
            out = decode(n, x1, x3)
            if 2 * ticket <= den:
                assert q in out
            assert all(1 < v < n and not n % v for v in out)
            draws.append([n, x1, x3, list(out)])
    print(json.dumps({
        "counts": dict(counter), "seed": 20261212, "seeded_trials": len(draws),
        "seeded_nonempty_returns": sum(bool(row[3]) for row in draws),
        "draw_sha256": sha256(json.dumps(draws, separators=(",", ":")).encode()).hexdigest(),
        "minima": {key: [str(v), n] for key, (v, n) in extrema.items()}
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
