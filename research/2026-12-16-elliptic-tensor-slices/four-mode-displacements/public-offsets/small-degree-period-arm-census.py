"""Enumerate small proper orders of n modulo primes on the three large panels."""
import argparse
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, lcm, log2, prod
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
HORIZONS = (2**12, 2**16, 2**20)
CAPS = (8, 16, 32, 64)
COHORTS = ("solved", "matched", "hard")


def primes_through(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p) // p + 1)
    return [p for p, flag in enumerate(sieve) if flag]


def arm_menu():
    cap = max(CAPS)
    multiple = lcm(*range(1, cap + 1))
    small_primes = primes_through(cap)
    menu = []
    for ell in primes_through(max(HORIZONS)):
        if ell > 5:
            bound = gcd(ell - 1, multiple)
            divisors = tuple(p for p in small_primes if bound % p == 0)
            menu.append((ell, bound, divisors))
    return menu


def eligible_arms(n, menu):
    arms, factors = [], []
    for ell, bound, divisors in menu:
        residue = n % ell
        if not residue:
            if 1 < ell < n:
                assert ell * (n // ell) == n
                factors.append([ell, str(n // ell)])
            continue
        if pow(residue, bound, ell) != 1:
            continue
        order = bound
        for p in divisors:
            while order % p == 0 and pow(residue, order // p, ell) == 1:
                order //= p
        if order <= max(CAPS) and order < ell - 1:
            assert pow(residue, order, ell) == 1
            assert all(pow(residue, order // p, ell) != 1 for p in divisors if order % p == 0)
            arms.append([ell, order])
    return arms, factors


def census(inputs):
    raw = inputs.read_bytes()
    rows = [json.loads(line) for line in raw.splitlines()]
    assert all(set(row) == {"cohort", "label", "n"} for row in rows)
    rows = [row for row in rows if row["cohort"] in COHORTS]
    assert Counter(row["cohort"] for row in rows) == dict.fromkeys(COHORTS, 28)
    assert len({int(row["n"]) for row in rows}) == len(rows)
    menu = arm_menu()
    output = [{
        "kind": "manifest", "input_file": inputs.name, "input_sha256": sha256(raw).hexdigest(),
        "cohorts": COHORTS, "horizons": HORIZONS, "caps": CAPS, "primes_examined": len(menu),
        "criterion": "5 < prime ell <= horizon, ell does not divide n, ord_ell(n) <= cap, ord_ell(n) < ell-1",
        "scope": "necessary for p and q to belong to one common proper subgroup of order <= cap",
        "metric_columns": ["prime_count", "prime_product", "log2_product", "log_product_over_log_n",
                           "product_fourth_power_exceeds_n"],
    }]
    for row in rows:
        n = int(row["n"])
        arms, factors = eligible_arms(n, menu)
        metrics = []
        for horizon in HORIZONS:
            by_cap = []
            for cap in CAPS:
                selected = [ell for ell, order in arms if ell <= horizon and order <= cap]
                product = prod(selected)
                by_cap.append([len(selected), str(product), log2(product),
                               log2(product) / log2(n), product**4 > n])
            metrics.append(by_cap)
        output.append({"kind": "input", **row, "arms": arms, "proper_divisions": factors,
                       "metrics": metrics})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=HERE / "torsor-four-slot-inputs.jsonl")
    parser.add_argument("--output", type=Path, help="write the complete per-input JSONL receipt")
    args = parser.parse_args()
    records = census(args.inputs)
    if args.output is not None:
        data = "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in records)
        args.output.write_text(data)
    rows = records[1:]
    print("horizon cap cohort count_exceeding_n_quarter max_log2_product max_log_fraction label")
    for h, horizon in enumerate(HORIZONS):
        for c, cap in enumerate(CAPS):
            for cohort in COHORTS:
                group = [r for r in rows if r["cohort"] == cohort]
                best = max(group, key=lambda r: r["metrics"][h][c][3])
                count = sum(r["metrics"][h][c][4] for r in group)
                max_bits = max(r["metrics"][h][c][2] for r in group)
                print(horizon, cap, cohort, count, f"{max_bits:.6f}",
                      f"{best['metrics'][h][c][3]:.8f}", best["label"])
    print("proper gcds", sum(len(r["proper_divisions"]) for r in rows))


if __name__ == "__main__":
    main()
