"""Replay the frozen 26-slot search on solved public moduli, then grade its local hit rates."""

import argparse
import json
from fractions import Fraction
from math import gcd, lcm, log2
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = HERE.parent / "cf-qr-multiplier-panel-inputs.json"
RECEIPTS = HERE / "solved-26-replay.jsonl"


def solved_panel():
    return [r for r in json.loads(PANEL.read_text()) if r["cohort"] == "solved"]


def run():
    from run_tensor import measure

    with RECEIPTS.open("w") as out:
        for r in solved_panel():
            result = measure(int(r["n"]), r["label"], 26)
            print(json.dumps(result, separators=(",", ":")), file=out, flush=True)


def hit_rate(p, q, exponent, sign_at_p):
    left = p - sign_at_p
    right = q + sign_at_p
    d_p = left // gcd(left, exponent)
    d_q = right // gcd(right, exponent)
    probability = Fraction(d_p + d_q - 2, d_p * d_q)
    return probability, d_p, d_q


def grade():
    keys = json.loads((HERE.parent / "bielliptic-horizontal-grading-keys.json").read_text())
    rows = [json.loads(line) for line in RECEIPTS.read_text().splitlines()]
    assert [(r["label"],r["n"]) for r in rows] == [(r["label"],r["n"]) for r in solved_panel()]
    smooth = lcm(*range(1, 4097))
    per_input = []
    chosen_rates, best_rates = [], []
    words = 2**25
    for row in rows:
        n = int(row["n"])
        p, q = sorted(map(int, keys[row["n"]]))
        assert p * q == n
        exponent = ((n*n - 1) * smooth) << (n.bit_length() + 1)
        sign = pow(row["D"], (p-1)//2, p)
        assert sign in (1, p-1)
        sign_q = pow(row["D"], (q-1)//2, q)
        sign = 1 if sign == 1 else -1
        assert sign_q == (-sign) % q
        actual, d_p, d_q = hit_rate(p, q, exponent, sign)
        reverse, _, _ = hit_rate(p, q, exponent, -sign)
        best = max(actual, reverse)
        assert best > 0
        chosen_rates.append(actual)
        best_rates.append(best)
        for arm in ("independent","one_origin"):
            if row[arm]["hit"]:
                f = row[arm]["hit"]["factor"]
                assert 1 < f < n and n % f == 0
        per_input.append(dict(label=row["label"], bits=n.bit_length(),
                              local_orders=[str(d_p), str(d_q)], single_word=[str(actual.numerator),str(actual.denominator)],
                              optimistic_single_word=[str(best.numerator), str(best.denominator)],
                              optimistic_information_bits=-log2(best)))

    def bounds(rates, slots):
        count = 1 << (slots - 1)
        upper = sum(min(1, count * u) for u in rates)
        lower = sum(count * u / (1 + (count - 1) * u) for u in rates)
        return float(lower), float(upper)

    # Slot counts for necessary and sufficient thresholds on the *expected* input count.
    first_possible = next(k for k in range(2, 2049) if bounds(best_rates, k)[1] >= 12)
    first_guaranteed = next(k for k in range(2, 2049) if bounds(best_rates, k)[0] >= 12)
    result = dict(inputs=len(rows), words_per_input_per_arm=words,
        cpu_seconds=sum(r["cpu"] for r in rows),
        proper_word_hits={arm:sum(r[arm]["hit"] is not None for r in rows) for arm in ("independent","one_origin")},
        setup_divisor_inputs=sum(bool(r["initial"] or r["setup"] or any(r["singular"]) or any(r["singleton"])) for r in rows),
        selected_26_expected_split_bounds=bounds(chosen_rates,26),
        optimistic_26_expected_split_bounds=bounds(best_rates,26),
        optimistic_min_slots_for_union_bound_12=first_possible,
        optimistic_min_slots_for_second_moment_12=first_guaranteed,
        per_input=per_input)
    (HERE / "solved-26-grade.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="per_input"},indent=2))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["run","grade"])
    args=parser.parse_args()
    (run if args.mode=="run" else grade)()

