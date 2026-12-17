"""Aggregate post-seal trace-zero diagnostic on the fixed matched control manifest."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent


def trace_zero_bound(r, clock, denominators):
    odd = r + 1
    while odd % 2 == 0:
        odd //= 2
    probability = Fraction(256 * sum(math.gcd(odd, clock * b) for b in denominators), odd)
    return min(Fraction(1), probability * Fraction(r + 1, r - 9))


def exponent_summary(bounds):
    logs = [math.log2(x.denominator) - math.log2(x.numerator) for x in bounds]
    return {"roles": len(bounds), "below_2_to_minus_50": sum(x * (1 << 50) < 1 for x in bounds),
            "minimum_median_maximum_negative_log2":
                [round(x, 4) for x in (min(logs), median(logs), max(logs))]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--grade-keys", type=Path, required=True)
    args = parser.parse_args()
    freeze = (HERE / "ordinary-critical-cross-slice-freeze.json").read_bytes()
    pairs = json.loads(args.grade_keys.read_text())
    moduli = []
    for _, label, decimal in json.loads(freeze)["rows"]:
        primes = list(map(int, pairs[label]))
        assert len(primes) == 2 and math.prod(primes) == int(decimal)
        moduli.append(primes)
    assert len(moduli) == 28
    eligible = [[r for r in pair if r % 4 == 3] for pair in moduli]
    output = {"control_manifest_sha256": hashlib.sha256(freeze).hexdigest(),
              "inputs": 28, "with_at_least_one_inert_j1728_role": sum(map(bool, eligible)),
              "with_two_inert_j1728_roles": sum(len(x) == 2 for x in eligible),
              "interpretation": "conditional regular linked hits on a fixed trace-zero role, including either twist orientation",
              "clock": {}}
    menus = {"frozen_odd": list(range(1, 256, 2)),
             "prime_right": [1] + [p for p in range(257, 1088, 2)
                                  if all(p % v for v in range(3, math.isqrt(p)+1, 2))]}
    for b1 in (255, 2047, 8191):
        clock = (1 << 16) * math.lcm(*range(1, b1+1, 2))
        result = output["clock"][str(b1)] = {}
        for name, denominators in menus.items():
            assert len(denominators) == 128
            all_caps = [[trace_zero_bound(r, clock, denominators) for r in pair] for pair in moduli]
            active = [trace_zero_bound(r, clock, denominators) for group in eligible for r in group]
            result[name] = {"actual_j1728_inert_roles_only": exponent_summary(active),
                            "envelope_if_either_role_has_trace_zero":
                                exponent_summary([max(caps) for caps in all_caps])}
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
