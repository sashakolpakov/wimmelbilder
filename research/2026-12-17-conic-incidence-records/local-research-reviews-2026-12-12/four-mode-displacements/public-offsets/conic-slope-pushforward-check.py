#!/usr/bin/env python3
"""Exhaust the stated conic pushforward over fixed, small known prime fields.

This has no composite inputs, search workers, external dependencies, networking,
or access to benchmark/private data. The only optional output is the named JSON
receipt next to this source. Run with --save to write that receipt.
"""

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time


PRIMES = (3, 5, 7, 11, 13, 17, 19)


def run():
    started = time.perf_counter()
    checks = Counter()
    failures = Counter()
    examples = {}
    counterexamples = []
    fields = []

    def check(name, condition, context):
        checks[name] += 1
        if not condition:
            failures[name] += 1
            if len(counterexamples) < 20:
                counterexamples.append({"check": name, **context})

    for p in PRIMES:
        roots = {v: [] for v in range(p)}
        for y in range(p):
            roots[y * y % p].append(y)
        inverse = {v: pow(v, -1, p) for v in range(1, p)}
        chi = {v: (0 if v == 0 else 1 if roots[v] else -1) for v in range(p)}
        summary = Counter()
        accepted_histogram = Counter()
        eligible_histogram = Counter()
        for A in range(p):
            for C in range(1, p):
                delta = (A * A - 4 * C) % p
                if not delta:
                    continue
                curve = {
                    (x, y)
                    for x in range(1, p)
                    for y in roots[x * (x * x + A * x + C) % p]
                    if y
                }
                for b in range(1, p):
                    summary["parameter_triples"] += 1
                    conic = {
                        (z, w)
                        for z in range(p)
                        for w in roots[b * (z * z + A * z + C) % p]
                    }
                    eligible_curve = {
                        (x, y) for x, y in curve if chi[x * inverse[b] % p] == 1
                    }
                    context = {"p": p, "A": A, "C": C, "b": b}
                    check("affine_conic_cardinality", len(conic) == p - chi[b], context)
                    check("zero_z_cardinality", sum(z == 0 for z, w in conic)
                          == 1 + chi[b * C % p], context)
                    check("zero_w_cardinality", sum(w == 0 for z, w in conic)
                          == 1 + chi[delta], context)
                    for u0 in range(1, p):
                        x0 = 4 * b * u0 * u0 % p
                        s0 = 2 * u0 % p
                        for w0 in roots[b * (x0 * x0 + A * x0 + C) % p]:
                            base = {**context, "u0": u0, "X0": x0, "w0": w0}
                            summary["base_tuples"] += 1
                            summary["base_tuples_w0_zero" if w0 == 0
                                    else "base_tuples_w0_nonzero"] += 1
                            by_slope = {}
                            for t in range(p):
                                denominator = (t * t - b) % p
                                numerator = (b * (2 * x0 + A) - 2 * w0 * t) % p
                                if denominator == 0:
                                    check("excluded_slope_has_no_affine_second_point",
                                          numerator != 0, {**base, "t": t})
                                    continue
                                z = (x0 + numerator * inverse[denominator]) % p
                                w = (w0 + t * (z - x0)) % p
                                by_slope[t] = (z, w)
                                check("image_is_on_conic", (z, w) in conic,
                                      {**base, "t": t, "image": [z, w]})
                            omitted = (x0, -w0 % p)
                            values = set(by_slope.values())
                            check("finite_slopes_injective", len(values) == len(by_slope), base)
                            check("finite_slopes_exact_image", values == conic - {omitted}, base)
                            check("finite_slopes_cardinality", len(by_slope) == p - 1 - chi[b], base)
                            accepted = {t: point for t, point in by_slope.items()
                                        if point[0] and point[1]}
                            expected = p - 2 - chi[b] - chi[b * C % p] - chi[delta] - int(w0 != 0)
                            check("accepted_count_formula", len(accepted) == expected,
                                  {**base, "actual": len(accepted), "expected": expected})
                            selected = {t: point for t, point in accepted.items()
                                        if chi[point[0] * inverse[b] % p] == 1}
                            # Select one square root for each abscissa; pin the
                            # root at the base to the specified 2*u0. Choosing
                            # another fixed root away from x0 merely swaps signs.
                            images = Counter()
                            for z, w in selected.values():
                                s = s0 if z == x0 else roots[z * inverse[b] % p][0]
                                images[(z, s * w % p)] += 1
                            minus_z0 = (x0, -s0 * w0 % p)
                            target = eligible_curve - {minus_z0}
                            check("eligible_exact_elliptic_image", set(images) == target, base)
                            check("eligible_point_uniformity", all(v == 1 for v in images.values()), base)
                            check("eligible_count_formula", len(selected)
                                  == len(eligible_curve) - int(w0 != 0), base)
                            weights = Counter(x for x, y in images)
                            target_x = {x for x, y in eligible_curve}
                            expected_weights = {x: (1 if x == x0 and w0 != 0 else 2)
                                                for x in target_x}
                            check("kummer_abscissa_weights", dict(weights) == expected_weights, base)
                            check("base_abscissa_weight", weights[x0] == int(w0 != 0), base)
                            summary["finite_slopes"] += len(by_slope)
                            summary["accepted_slopes"] += len(accepted)
                            summary["eligible_slopes"] += len(selected)
                            accepted_histogram[len(accepted)] += 1
                            eligible_histogram[len(selected)] += 1
                            example_key = ("w0_zero" if w0 == 0 else "w0_nonzero") + "_b_" + str(chi[b])
                            if not selected:
                                example_key += "_empty_eligible"
                            if example_key not in examples:
                                examples[example_key] = {
                                    **base, "chi_b": chi[b], "chi_bC": chi[b * C % p],
                                    "chi_delta": chi[delta], "finite_slopes": len(by_slope),
                                    "accepted_slopes": len(accepted), "eligible_slopes": len(selected),
                                    "omitted_conic_point": list(omitted),
                                    "minus_Z0": list(minus_z0),
                                    "eligible_curve_points_before_omission": sorted(eligible_curve),
                                    "eligible_curve_points_after_omission": sorted(images),
                                    "eligible_abscissa_weights": dict(sorted(weights.items())),
                                    "finite_slope_images": {str(t): list(point)
                                                            for t, point in by_slope.items()},
                                }
        fields.append({"p": p, **summary,
                       "accepted_count_histogram": dict(sorted(accepted_histogram.items())),
                       "eligible_count_histogram": dict(sorted(eligible_histogram.items()))})

    source = Path(__file__).resolve()
    return {
        "schema": "conic-slope-pushforward-small-prime-census-v1",
        "status": "verified" if not failures else "failed",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_name": source.name,
        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "scope": "Exhaustive over listed small known prime fields only; no composite inputs or benchmark data.",
        "primes": list(PRIMES),
        "parameter_domain": "All A in F_p, b,C,u0 in F_p^*, A^2-4C != 0; every w0 solving w0^2=b(X0^2+A X0+C), X0=4b*u0^2.",
        "sampling_assumptions": "t uniform in F_p, conditioned on t^2!=b, z*w!=0, chi(z/b)=+1; square-root choice is a fixed function of z, anchored by sqrt(X0/b)=2*u0. An empty conditioned set defines no probability distribution.",
        "identities": {
            "affine_conic_size": "p-chi(b)",
            "finite_slope_size": "p-1-chi(b)",
            "finite_slope_image": "Affine conic minus (X0,-w0), including w0=0.",
            "accepted_slope_size": "p-2-chi(b)-chi(b*C)-chi(A^2-4*C)-1_{w0!=0}",
            "eligible_image": "{(X,Y) in E(F_p): X*Y!=0, chi(X/b)=+1} minus {-Z0}",
            "eligible_slope_size": "size of eligible elliptic set before omission minus 1_{w0!=0}",
            "eligible_point_weight": "One slope per retained elliptic point.",
            "eligible_abscissa_weight": "Two slopes per eligible abscissa, except X0 has one when w0!=0; X0 has zero when w0=0.",
        },
        "totals": {key: sum(row.get(key, 0) for row in fields)
                   for key in ("parameter_triples", "base_tuples", "base_tuples_w0_zero",
                               "base_tuples_w0_nonzero", "finite_slopes", "accepted_slopes", "eligible_slopes")},
        "checks": dict(sorted(checks.items())),
        "failures": dict(sorted(failures.items())),
        "counterexamples": counterexamples,
        "fields": fields,
        "examples": examples,
        "elapsed_seconds": time.perf_counter() - started,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", action="store_true", help="Write the sibling JSON receipt.")
    args = parser.parse_args()
    result = run()
    rendered = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.save:
        destination = Path(__file__).resolve().with_suffix(".json")
        destination.write_text(rendered)
        print(json.dumps({"receipt": str(destination), "status": result["status"],
                          "totals": result["totals"], "failures": result["failures"],
                          "elapsed_seconds": result["elapsed_seconds"]}, indent=2))
    else:
        print(rendered, end="")
    raise SystemExit(0 if result["status"] == "verified" else 1)
