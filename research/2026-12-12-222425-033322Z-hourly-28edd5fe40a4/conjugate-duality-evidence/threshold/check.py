"""Preregistered exact control; factorization belongs only to this grader."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import random

from receiver import (BASE, LEVELS, draw_panel, load_tables,
                      make_boolean_sources, symmetric_value, threshold_divisor)

BASES = (5, 7, 11, 13)
SIZES = (1, 4, 8)
PROTOCOL_SHA = "cd6dec528701810e27f37d061e72f6a69e63a2d25e1b2cecccfb286084743ba0"


def fixture_panel():
    fixtures = {}
    for exponents in product(range(3), repeat=4):
        if sum(exponents) >= 2:
            n = prod(p**e for p, e in zip(BASES, exponents))
            fixtures[n] = tuple((p, e) for p, e in zip(BASES, exponents) if e)
    for p in BASES:
        for e in (3, 4):
            fixtures[p**e] = ((p, e),)
    assert len(fixtures) == 84
    return sorted(fixtures.items())


def pair_product(x, y, a, p):
    return ((x[0]*y[0] + a*x[1]*y[1]) % p,
            (x[0]*y[1] + x[1]*y[0]) % p)


def direct_value(terms, p, a, u, v):
    """Independent two-coordinate algebra; no symmetric recurrence."""
    degree = max(i for i, j, c in terms)
    xs, ys = [(1, 0)], [(1, 0)]
    for _ in range(degree):
        xs.append(pair_product(xs[-1], (u, v), a, p))
        ys.append(pair_product(ys[-1], (u, -v), a, p))
    total = [0, 0]
    for i, j, c in terms:
        x = pair_product(xs[i], ys[j], a, p)
        if i != j:
            y = pair_product(xs[j], ys[i], a, p)
            x = (x[0]+y[0], x[1]+y[1])
        total[0] = (total[0] + c*x[0]) % p
        total[1] = (total[1] + c*x[1]) % p
    assert total[1] == 0
    return total[0]


def main(transcript=None):
    assert sha256((BASE / "protocol.md").read_bytes()).hexdigest() == PROTOCOL_SHA
    tables = load_tables()

    @lru_cache(maxsize=None)
    def native_row(p, a, u, v):
        values = tuple(direct_value(tables[level], p, a, u, v) for level in LEVELS)
        return next((i for i, x in enumerate(values) if x == 0), len(LEVELS))

    exhaustive = 0
    for p in (5, 7):
        for a in range(1, p):
            for u in range(p):
                for v in range(p):
                    for level in LEVELS:
                        assert symmetric_value(tables[level], 2*u, u*u-a*v*v, p) == \
                            direct_value(tables[level], p, a, u, v)
                        exhaustive += 1
    counts = Counter()
    queries = Counter()
    per_fixture = []
    transcript_hash = sha256()
    transcript_bytes = 0
    sink = open(transcript, "wb") if transcript else None
    try:
        for n, factorization in fixture_panel():
            rng = random.Random(202612122201+n)
            local = Counter()
            for panel_index in range(61):
                cohort = "uniform_unit" if panel_index < 60 else "fixed_a_one"
                a, rows = draw_panel(n, rng, fixed_a=None if panel_index < 60 else 1)
                native = []
                inert = []
                for p, e in factorization:
                    sign = 1 if pow(a % p, (p-1)//2, p) == 1 else -1
                    if sign == -1:
                        inert.append(p)
                    first = [native_row(p, a % p, u % p, v % p) for u, v in rows]
                    if sign == -1:
                        assert all(index <= LEVELS.index(p) for index in first)
                    native.append({"p": p, "exponent": e, "character": sign,
                                   "row_first_levels": [LEVELS[i] if i < 6 else None
                                                        for i in first]})
                target = min(inert) if inert else None
                sources = make_boolean_sources(n, a, rows, tables)
                outputs = []
                last_threshold = -1
                for h in SIZES:
                    law = [any(all(row is not None and row <= level
                                       for row in item["row_first_levels"][:h])
                               for item in native) for level in LEVELS]
                    assert all(sources[h](level) == bit for level, bit in zip(LEVELS, law))
                    assert sources[h](1) is False
                    index = next((i for i, bit in enumerate(law) if bit), 6)
                    assert index >= last_threshold
                    last_threshold = index
                    threshold = LEVELS[index] if index < 6 else None
                    if target is not None:
                        assert threshold is not None and threshold <= target
                    trace = []
                    def traced(bound):
                        answer = sources[h](bound)
                        assert type(answer) is bool
                        trace.append([bound, answer])
                        return answer
                    answer = threshold_divisor(n, traced)
                    expected = threshold if threshold and 1 < threshold < n and n % threshold == 0 else None
                    assert answer == expected
                    assert answer is None or (1 < answer < n and n % answer == 0)
                    if threshold is None:
                        outcome = "no_true_threshold_within_cap"
                    elif answer is None:
                        outcome = "early_nondivisor_threshold"
                    elif target is None:
                        outcome = "successful_incidental_divisor_no_inert_target"
                    elif answer == target:
                        outcome = "success_least_inert"
                    else:
                        outcome = "verified_divisor_different_from_least_inert"
                    key = f"{cohort}/h={h}/{outcome}"
                    counts[key] += 1
                    local[key] += 1
                    counts[f"{cohort}/h={h}/total"] += 1
                    if target is None:
                        counts[f"{cohort}/h={h}/no_inert_target"] += 1
                    queries[len(trace)] += 1
                    outputs.append({"h": h, "full_boolean_law": law,
                                    "reader_queries": trace, "reader_output": answer,
                                    "grader_first_threshold": threshold, "outcome": outcome})
                record = {"n": n, "panel": panel_index, "cohort": cohort,
                          "public_a": a, "public_rows": rows,
                          "grader_native_data": native, "grader_least_inert": target,
                          "readers": outputs}
                data = (json.dumps(record, sort_keys=True, separators=(",", ":"))+"\n").encode()
                transcript_hash.update(data)
                transcript_bytes += len(data)
                if sink:
                    sink.write(data)
            per_fixture.append({"n": n, "grader_factorization": factorization,
                                "outcomes": dict(sorted(local.items()))})
    finally:
        if sink:
            sink.close()
    result = {"protocol_sha256": PROTOCOL_SHA, "prime_levels": LEVELS,
              "native_bases": BASES, "moduli": 84, "random_panels_per_modulus": 60,
              "fixed_a_one_panels_per_modulus": 1, "panels": 84*61,
              "reader_runs": 84*61*3, "exhaustive_forward_comparisons": exhaustive,
              "native_row_cache_entries": native_row.cache_info().currsize,
              "boolean_queries_by_run_length": dict(sorted(queries.items())),
              "outcomes": dict(sorted(counts.items())), "per_fixture": per_fixture,
              "transcript": {"records": 84*61, "bytes": transcript_bytes,
                             "sha256": transcript_hash.hexdigest()},
              "assertions": {"all_returned_divisors_verified": True,
                             "all_native_laws_match_public_source": True,
                             "all_prefix_thresholds_nondecreasing": True,
                             "all_inert_targets_hit_within_cap": True},
              "scope": "Finite B<=13 only. Native factors are grader metadata, never reader/source inputs."}
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transcript", type=Path)
    args = parser.parse_args()
    main(args.transcript)
