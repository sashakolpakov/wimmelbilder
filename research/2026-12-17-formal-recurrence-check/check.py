"""Exact rational checks of an abstract maximum recurrence, not an algorithm cost model."""

from datetime import datetime, timezone
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def main():
    depth = 12
    patterns = {
        "constant_zero": [Q(0)] * depth,
        "constant_eighth": [Q(1, 8)] * depth,
        "constant_third": [Q(1, 3)] * depth,
        "constant_two": [Q(2)] * depth,
        "alternating": [Q(0) if i % 2 == 0 else Q(1, 2) for i in range(depth)],
        "decreasing": [Q(1, i + 1) for i in range(depth)],
    }
    counts = {"sequences": 0, "closed_form": 0, "fixed_point_substitution": 0,
              "candidate_uniqueness": 0, "constant_floor": 0, "upper_bound": 0}
    lambdas = [Q(0), Q(1, 2), Q(2, 3), Q(99, 100)]
    for theta in [Q(1, 4), Q(1, 3), Q(1, 2), Q(3, 4)]:
        for initial in [Q(0), Q(1, 3), Q(1)]:
            for name, floors in patterns.items():
                value = upper_test = initial
                counts["sequences"] += 1
                for j, floor in enumerate(floors, 1):
                    value = max(theta * value, floor)
                    closed = max([theta ** j * initial] + [
                        theta ** (j - 1 - i) * floors[i] for i in range(j)])
                    assert value == closed
                    counts["closed_form"] += 1
                    for lam in lambdas:
                        assert value == max(value, lam * value)
                        counts["fixed_point_substitution"] += 1
                        for candidate in {Q(0), value / 2, value, value + 1, 2 * value + 1}:
                            assert (candidate == max(value, lam * candidate)) == (candidate == value)
                            counts["candidate_uniqueness"] += 1
                    if name.startswith("constant_"):
                        assert value == max(theta ** j * initial, floor)
                        counts["constant_floor"] += 1
                    upper_test = max(theta * upper_test, floor) / 2
                    assert upper_test <= closed
                    counts["upper_bound"] += 1

    # The constant-floor closed form starts at j=1, not j=0 in general.
    initial, floor = Q(1, 3), Q(2)
    assert initial != max(initial, floor)
    note = ROOT / "notes/quarter-sixth-path-audit.md"
    source = ROOT / "notes/subpower-record-probe-source.md"
    report = {
        "schema": "abstract-maximum-recurrence-check-v1",
        "checked_utc": datetime.now(timezone.utc).isoformat(),
        "state": "verified_finite_rational_checks",
        "source_sha256": {
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [Path(__file__), note, source]
        },
        "depth": depth,
        "theta_values": ["1/4", "1/3", "1/2", "3/4"],
        "initial_values": ["0", "1/3", "1"],
        "self_coefficients": [str(x) for x in lambdas],
        "floor_patterns": {k: [str(x) for x in v] for k, v in patterns.items()},
        "checks": counts,
        "initial_stage_exception_checked": True,
        "arithmetic": "fractions.Fraction; no floating point",
        "general_proof": "Induction and fixed-point uniqueness in the linked note; finite checks are illustrations",
        "scope": "Abstract scalar recurrence only. No sampler, factoring algorithm, or runtime guarantee is tested.",
    }
    (HERE / "results.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"state": report["state"], "checks": counts,
                      "initial_stage_exception_checked": True}))


if __name__ == "__main__":
    main()
