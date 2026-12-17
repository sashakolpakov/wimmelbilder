"""Grade actual period volumes on the two known cohorts of the sealed public census."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import isqrt, lcm, prod
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
SEALED = "ae6669cc5a0cc2e59b41ff0452a48c6b955676fccdcd9b4b16d450e22e4f4b17"


def factor_primes(value):
    factors = []
    k = 2
    while k * k <= value:
        if value % k == 0:
            factors.append(k)
            while value % k == 0:
                value //= k
        k += 1
    if value > 1:
        factors.append(value)
    return factors


@lru_cache(maxsize=None)
def order_factors(ell):
    return factor_primes(ell - 1)


def exact_order(x, ell):
    d = ell - 1
    for f in order_factors(ell):
        while d % f == 0 and pow(x, d // f, ell) == 1:
            d //= f
    return d


def arm_menu(horizon, cap):
    sieve = bytearray(b"\x01") * (horizon + 1)
    for divisor in range(2, isqrt(horizon) + 1):
        if sieve[divisor]:
            sieve[divisor*divisor::divisor] = bytes((horizon - divisor*divisor)//divisor + 1)
    menu = []
    for ell in range(7, horizon + 1):
        if sieve[ell]:
            divisors = tuple(j for j in range(1, cap+1) if (ell-1) % j == 0)
            maxima = tuple(d for d in divisors if not any(t > d and t % d == 0 for t in divisors))
            menu.append((ell, maxima))
    return menu


def grade(row, primes, menu, caps, horizons):
    n = int(row["n"])
    p, q = primes
    assert 1 < p < q and p*q == n
    public = dict(row["arms"])
    seen_public = set()
    pairs = []
    for ell, tests in menu:
        if n % ell == 0:
            continue
        x, y = p % ell, q % ell
        if ell in public:
            a, b = exact_order(x, ell), exact_order(y, ell)
            assert exact_order(x*y % ell, ell) == public[ell] and lcm(a, b) % public[ell] == 0
            seen_public.add(ell)
        else:
            if not any(pow(x, d, ell) == 1 for d in tests):
                continue
            if not any(pow(y, d, ell) == 1 for d in tests):
                continue
            a, b = exact_order(x, ell), exact_order(y, ell)
        if max(a, b) <= max(caps):
            pairs.append((ell, a, b))
    assert seen_public == set(public)
    result = []
    for horizon in horizons:
        for cap in caps:
            by_type = {name: [] for name in ("common_proper", "common", "separate", "separate_outside_public")}
            for ell, a, b in pairs:
                if ell > horizon or max(a, b) > cap:
                    continue
                by_type["separate"].append(ell)
                joint = lcm(a, b)
                if joint <= cap:
                    by_type["common"].append(ell)
                    if joint < ell-1:
                        assert ell in public and public[ell] <= cap
                        by_type["common_proper"].append(ell)
                if ell not in public or public[ell] > cap:
                    by_type["separate_outside_public"].append(ell)
            result.append({
                "horizon": horizon, "cap": cap,
                **{name: [len(arms), str(prod(arms)), prod(arms)**4 > n] for name, arms in by_type.items()},
            })
    return {"cohort": row["cohort"], "label": row["label"], "metrics": result}


def main():
    raw = (HERE / "small-degree-period-arm-census.jsonl").read_bytes()
    assert sha256(raw).hexdigest() == SEALED
    manifest, *all_rows = map(json.loads, raw.splitlines())
    rows = [r for r in all_rows if r["cohort"] in ("solved", "matched")]
    assert Counter(r["cohort"] for r in rows) == {"solved": 28, "matched": 28}
    historical = json.loads((HERE.parents[1] / "cubic-reproducibility-audit/known-rsa/grading-key.json").read_text())
    generated = json.loads((HERE / "six-isogeny-neighbor-generated-keys.json").read_text())
    known = {
        "solved": [sorted((int(r["p"]), int(r["q"]))) for r in historical],
        "matched": [sorted(map(int, pair)) for pair in generated.values()],
    }
    lookup = {cohort: {prod(pair): pair for pair in pairs} for cohort, pairs in known.items()}
    caps, horizons = manifest["caps"], manifest["horizons"]
    menu = arm_menu(max(horizons), max(caps))
    assert len(menu) == manifest["primes_examined"]
    grades = [grade(r, lookup[r["cohort"]][int(r["n"])], menu, caps, horizons) for r in rows]
    result = {"public_sha256": SEALED, "metric_columns": ["prime_count", "prime_product", "product_fourth_power_exceeds_n"],
              "rows": grades}
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
