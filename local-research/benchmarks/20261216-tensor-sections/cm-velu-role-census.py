"""Public CM/arm selection and optional known-factor incidence grading."""

import argparse
import json
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm, log2
from pathlib import Path
from runpy import run_path

from flint import fmpz


HERE = Path(__file__).resolve().parent
# PARI polclass confirms these integers; the Gaussian chart has first priority.
MODELS = ((-4, 1728), (-3, 0), (-7, -3375), (-8, 8000), (-11, -32768),
          (-19, -884736), (-43, -884736000), (-67, -147197952000),
          (-163, -262537412640768000))
ARMS = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97)
GUARD = 15908
BASE_COFACTOR = lcm(*range(1, 257))


@lru_cache
def ordinary_abs_trace(prime, disc):
    norm_traces = run_path(str(HERE / "cm-tensor-independent-grade.py"))["traces"]
    values = {abs(t) for t in norm_traces(prime, -disc)}
    if disc == -4:
        values = {t for t in values if t % 4 == 2}
    if disc == -3:
        values = {t for t in values if t % 2 == 0}
    assert len(values) == 1
    return values.pop()


def ell_order_probability_upper(prime, trace, ell, cofactor):
    k = ell * cofactor
    bound = 0
    for t in (-trace, trace):
        order = prime + 1 - t
        if order % ell == 0:
            bound += gcd(order, k * gcd(k, prime - 1))
    return min(Fraction(1), Fraction(bound, 2 * prime))


def read(name):
    return json.loads((HERE / name).read_text())


def select(n):
    choices = []
    for disc, _ in MODELS:
        if fmpz(disc).jacobi(n) != -1:
            continue
        choices.extend((disc, ell) for ell in ARMS if
                       pow(disc, (ell - 1) // 2, ell) == 1 and
                       pow(n, (ell - 1) // 2, ell) == ell - 1)
    return choices


def grade(choices, primes):
    options = []
    n = primes[0]*primes[1]
    for disc, ell in choices:
        signs = [int(fmpz(disc).jacobi(r)) for r in primes]
        assert sorted(signs) == [-1, 1]
        p = primes[signs.index(-1)]
        q = primes[signs.index(1)]
        assert q != p and min(p, q) > GUARD
        permitted = pow(-p, (ell - 1) // 2, ell) == 1
        if permitted:
            assert pow(q, (ell - 1) // 2, ell) == ell - 1
        trace = ordinary_abs_trace(q, disc)
        native_x = p % ell == ell - 1 and ((q + 1)**2 - trace**2) % ell == 0
        assert not native_x or permitted
        cofactor = (n*n-1)*BASE_COFACTOR
        while cofactor % ell == 0:
            cofactor //= ell
        bound = (ell_order_probability_upper(p, 0, ell, cofactor) *
                 ell_order_probability_upper(q, trace, ell, cofactor))
        assert bool(bound) == native_x
        options.append({"discriminant": disc, "ell": ell, "inert_prime": str(p),
                        "ordinary_abs_trace": str(trace), "bilateral_line": permitted,
                        "inert_base_x_possible": p % ell == ell - 1, "bilateral_base_x": native_x,
                        "base_x_haar_probability_upper_num": str(bound.numerator),
                        "base_x_haar_probability_upper_den": str(bound.denominator)})
    return options


def summarize(rows, graded):
    summary = {"inputs": len(rows), "any_public_pair": sum(bool(r["pairs"]) for r in rows),
               "public_pairs": sum(len(r["pairs"]) for r in rows)}
    if graded:
        options = [o for r in rows for o in r["graded"]]
        firsts = [r["graded"][0] for r in rows if r["graded"]]
        probable = "inert_base_x_possible"
        summary.update({
            "viable_line_pairs": sum(o["bilateral_line"] for o in options),
            "inputs_any_viable_line": sum(any(o["bilateral_line"] for o in r["graded"]) for r in rows),
            "first_arm_viable_line": sum(o["bilateral_line"] for o in firsts),
            "inert_base_x_possible_pairs": sum(o[probable] for o in options),
            "inputs_any_inert_base_x_possible": sum(any(o[probable] for o in r["graded"]) for r in rows),
            "first_arm_inert_base_x_possible": sum(o[probable] for o in firsts),
            "bilateral_base_x_pairs": sum(o["bilateral_base_x"] for o in options),
            "inputs_any_bilateral_base_x": sum(any(o["bilateral_base_x"] for o in r["graded"]) for r in rows),
            "first_arm_bilateral_base_x": sum(o["bilateral_base_x"] for o in firsts),
        })
        for key, menu in (("first", firsts), ("all", options)):
            total = sum(Fraction(int(o["base_x_haar_probability_upper_num"]),
                                 int(o["base_x_haar_probability_upper_den"])) for o in menu)
            summary[f"{key}_menu_log2_expected_receipts_upper_four_Haar_starts"] = (
                None if not total else 2 + log2(total.numerator) - log2(total.denominator))
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--grade", action="store_true", help="open solved and generated keys")
    args = parser.parse_args()
    panel = [r for r in read("cf-qr-multiplier-panel-inputs.json") if r["cohort"] in ("hard","solved")]
    panel += [r for r in read("six-isogeny-neighbor-inputs.json") if r["cohort"] == "matched"]
    by_cohort = {k: [] for k in ("hard", "solved", "matched")}
    roughness_divisor = 1
    for prime in range(2, GUARD + 1):
        if fmpz(prime).is_prime():
            roughness_divisor *= prime
    if args.grade:
        solved = read("bielliptic-horizontal-grading-keys.json")
        matched = read("six-isogeny-neighbor-generated-keys.json")
    for row in panel:
        n = int(row["n"])
        cohort, label = row["cohort"], row["label"]
        assert gcd(n, roughness_divisor) == 1
        pairs = select(n)
        r = {"label": label, "n": str(n), "pairs": pairs}
        if args.grade and cohort != "hard":
            values = solved[row["n"]] if cohort == "solved" else matched[label]
            primes = list(map(int, values))
            assert primes[0] * primes[1] == n
            r["graded"] = grade(pairs, primes)
        by_cohort[cohort].append(r)
    assert all(len(rows)==28 for rows in by_cohort.values())
    report = {"models": MODELS, "arm_primes": ARMS, "small_prime_guard": GUARD}
    for cohort, rows in by_cohort.items():
        report[cohort] = {"summary": summarize(rows, args.grade and cohort != "hard"),
                          "rows": rows}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
