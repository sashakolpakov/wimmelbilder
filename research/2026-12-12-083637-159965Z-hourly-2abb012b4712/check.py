"""Exact enumeration for the frozen repeated-quadratic design. Python stdlib."""
import json
from collections import Counter
from fractions import Fraction as F
from math import gcd, prod


def units(n):
    return [a for a in range(n) if gcd(a, n) == 1]


def legendre(b, p):
    t = pow(b, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def local_counts(n, p):
    """Enumerate actual unit outcomes for every coefficient and address.

    The unused independent scrambler contributes the same multiplicity in
    either branch. Divide it out before enumeration.
    """
    unit = units(n)
    rows = []
    for z in range(n):
        outcomes = [z * u * u % n for u in unit] if z % p else unit
        rows.append(Counter(outcomes))
    table = {}
    tests = 0
    for a in range(n):
        for c in range(n):
            delta = (a * a - 4 * c) % n
            ct = Counter()
            for t in range(n):
                ct.update(rows[(t*t + a*t + c) % n])
            for b in unit:
                relative = F(ct[b], n)
                eps = legendre(b, p)
                expected = 1 + eps * F(p - 1 if delta % p == 0 else -1, p)
                assert relative == expected
                key = (delta % p == 0, eps)
                assert table.setdefault(key, relative) == relative
                tests += 1
    return table, tests


def flag_probability(p, eps, k):
    ratio = (F(2*p-1, p-1) if eps == 1 else F(1, p+1)) ** k / (p-1)
    return ratio / (1+ratio)


def test_composite(n, primes, tables):
    checked = cells = 0
    longest = 3 * n.bit_length()
    mixed = []
    for b in units(n):
        signs = {p: legendre(b, p) for p in primes}
        for k in [1, 2, 3, longest]:
            weights = [prod(tables[p][d % p == 0, signs[p]] for p in primes) ** k
                       for d in range(n)]
            total = sum(weights)
            z = 1
            coprime = full = F(1)
            for p in primes:
                eps = signs[p]
                odds = flag_probability(p, eps, k)
                assert sum(weights[::p]) / total == odds
                v = p
                while n % (v*p) == 0:
                    v *= p
                coprime *= 1-odds
                full *= odds * F(p,v)
                z_p = (1-F(1,p)) * (1-F(eps,p))**k + F(1,p)*(1+eps*F(p-1,p))**k
                if k == 3:
                    assert z_p == 1 + 3*F(p-1,p*p) + eps*F((p-1)*(p-2),p**3)
                z *= z_p
            hit = sum(w for d,w in enumerate(weights) if 1 < gcd(n,d) < n) / total
            assert total / n == z
            assert hit == 1 - coprime - full
            if k == longest and set(signs.values()) == {-1, 1}:
                mixed.append(hit)
            checked += 1
            cells += n
    return {"modulus": n, "target_count_pairs":checked, "discriminants":cells,
            "long_count":longest, "mixed_targets":len(mixed),
            "long_mixed_split_range": [str(min(mixed)), str(max(mixed))] if mixed else []}


def main():
    configs = [(3,3),(5,5),(7,7),(9,3),(25,5),(11,11)]
    tables, checked = {}, {}
    for n,p in configs:
        t, count = local_counts(n,p)
        assert tables.setdefault(p,t) == t
        checked[n] = count
    settings = [(9,[3]),(15,[3,5]),(25,[5]),(35,[5,7]),(45,[3,5]),(77,[7,11])]
    results = [test_composite(n, ps, tables) for n,ps in settings]
    print(json.dumps({"local_coefficient_targets":checked, "local_comparisons":sum(checked.values()),
                      "composites":results,
                      "target_count_comparisons":sum(r["target_count_pairs"] for r in results),
                      "discriminants_checked":sum(r["discriminants"] for r in results)}, indent=2))


if __name__ == "__main__":
    main()
