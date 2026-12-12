"""Post-protocol extension that checks every advertised gcd on each physical parent."""
import json
from fractions import Fraction
from math import gcd, prod
from pathlib import Path


def local_weight(u, prime, targets):
    blocks = {}
    for position, target in enumerate(targets, 1):
        address = pow(u, position, prime)
        sign = pow(target, (prime - 1) // 2, prime)
        blocks.setdefault(address, []).append(sign)
    factors = []
    for signs in blocks.values():
        same = all(sign == signs[0] for sign in signs)
        multiplier = 2 ** (len(signs) - 1) if same else 0
        factors.append(Fraction(1 + (prime - 1) * multiplier, prime))
    return prod(factors)


def audit(record, factors):
    modulus, k = record["n"], record["k"]
    targets = [record["b"]] + [1] * (k - 1)
    total = any_short = split = simultaneous = single = Fraction()
    for u in range(1, modulus):
        if gcd(u, modulus) != 1:
            continue
        weight = prod(local_weight(u, p, targets) for p in factors)
        divisors = [gcd(pow(u, j, modulus) - 1, modulus) for j in range(1, k)]
        short = [any(d % p == 0 for d in divisors) for p in factors]
        total += weight
        any_short += weight * any(short)
        split += weight * any(1 < d < modulus for d in divisors)
        simultaneous += weight * all(short)
        single += weight * (1 < divisors[0] < modulus)
    beta, both, gcd_list, gcd_one = [x / total for x in (any_short, simultaneous, split, single)]
    assert beta == Fraction(record["full_vs_generic_tv"])
    assert both == Fraction(record["simultaneous_short"])
    assert gcd_one == Fraction(record["split"])
    assert beta - both <= gcd_list <= beta
    return {"n": modulus, "b": targets[0], "k": k, "full_vs_generic_tv": str(beta),
            "both_short": str(both), "all_gcd_split": str(gcd_list), "first_gcd_split": str(gcd_one)}


if __name__ == "__main__":
    path = Path(__file__).with_name("results.json")
    cases = json.loads(path.read_text())["fixed_mixed_targets"]
    factors = {77: (7, 11), 143: (11, 13), 323: (17, 19)}
    print(json.dumps([audit(row, factors[row["n"]]) for row in cases], indent=2, sort_keys=True))
