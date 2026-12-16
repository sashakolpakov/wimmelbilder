"""Enumerate the local quadratic-character graph for the fixed CM/arm menu."""

from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path
import json


def main():
    definitions = run_path(str(Path(__file__).with_name("cm-velu-role-census.py")))
    discs = tuple(d for d, _ in definitions["MODELS"])
    arms = definitions["ARMS"]
    adj = [[i for i, d in enumerate(discs) if pow(d, (ell - 1) // 2, ell) == 1]
           for ell in arms]
    valid = accessible = total = 0
    for orientations in product((-1, 0, 1), repeat=len(discs)):
        multiplicity = 2 ** orientations.count(0)
        active = [{orientations[i] for i in neighbors} - {0} for neighbors in adj]
        excluded = prod(4 - len(signs) for signs in active)
        no_pair = prod(4 if not signs else 2 for signs in active)
        valid += multiplicity * (4**len(arms) - excluded)
        accessible += multiplicity * (4**len(arms) - no_pair)
        total += multiplicity * 4**len(arms)
    def fraction(numerator, denominator):
        value = Fraction(numerator, denominator)
        return {"exact": str(value), "approx": float(value)}
    print(json.dumps({"fields": len(discs), "arms": len(arms), "field_patterns": 3**len(discs),
                      "public_pair": fraction(accessible, total),
                      "first_bilateral_line": fraction(accessible, 2 * total),
                      "any_bilateral_line": fraction(valid, total)}, indent=2))


if __name__ == "__main__":
    main()
