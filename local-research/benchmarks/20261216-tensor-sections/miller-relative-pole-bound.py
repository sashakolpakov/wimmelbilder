"""Geometric punctures and a rational upper bound for the frozen 24 relative Miller slots."""

import argparse
import json
from fractions import Fraction
from math import gcd, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent


def chart():
    magnitudes = set(range(1, 118))
    aliases = {659: [], 1318: []}
    for i in range(1, 25):
        j = 69 + 2 * i
        magnitudes.update((i, j, 2048 * i))
        for h in range(12):
            for sign in (-1, 1):
                delta = abs(j - sign * (2**h) * i)
                assert delta != 0
                magnitudes.add(delta)
                for order, hits in aliases.items():
                    if delta % order == 0:
                        hits.append([i, h, sign])
    assert aliases == {659: [[1, 11, 1]], 1318: []}
    # Count geometric points once per exact order in the union of E[2b].
    orders = set()
    for b in magnitudes:
        for d in range(1, isqrt(2*b) + 1):
            if 2*b % d == 0:
                orders.update((d, 2*b // d))
    jordan = {}
    for order in sorted(orders):
        jordan[order] = order**2 - sum(count for d, count in jordan.items() if order % d == 0)
    return dict(magnitudes=len(magnitudes), orders=len(orders), puncture_bound=sum(jordan.values()), aliases=aliases)


def role_bound(r, sign, exponent, punctures):
    group_order = r - sign
    residual = group_order // gcd(group_order, exponent)
    sqrt_upper = isqrt(r) + 1
    denominator = r + 1 - 2 * sqrt_upper - punctures
    error = min(Fraction(1), Fraction(punctures * sqrt_upper, denominator)) if denominator > 0 else Fraction(1)
    return Fraction(1, residual) + (1 - Fraction(1, residual)) * error


def grade_solved(punctures):
    inputs = json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    solved = [row for row in inputs if row["cohort"] == "solved"]
    sealed = [json.loads(line) for line in (HERE/"miller-relative-solved.jsonl").read_text().splitlines()]
    assert [r["label"] for r in sealed] == [r["label"] for r in solved]
    keys = json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    summary = {}
    total = Fraction(0)
    for row in solved:
        n = int(row["n"])
        p, q = sorted(map(int, keys[row["n"]]))
        assert p*q == n
        exponent = (n+1)*lcm(*range(1,65))
        # Optimistic for the search: grant the more favorable of BOTH possible Jacobi orientations.
        upper = max(
            role_bound(p, sign, exponent, punctures) + role_bound(q, -sign, exponent, punctures)
            for sign in (-1,1)
        )
        probability = min(1, (2**23)*upper)
        summary[row["label"]] = float(probability)
        total += probability
    print(json.dumps(dict(model="any accepted fixed curve, uniform regular point; both orientations maximized",
                          per_input_upper=summary, expected_inputs_upper=float(total)),indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grade-solved", action="store_true")
    args = parser.parse_args()
    result = chart()
    if args.grade_solved:
        grade_solved(result["puncture_bound"])
    else:
        print(json.dumps(result, indent=2))

