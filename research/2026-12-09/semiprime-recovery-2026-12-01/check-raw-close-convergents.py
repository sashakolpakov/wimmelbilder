"""Finite check of the close primitive pairs used by the raw interval proof."""
from math import gcd, isqrt
from pathlib import Path
import hashlib
import json


def check():
    bound = 40
    cases = near = 0
    for u in range(1, 31):
        for v in range(1, 31):
            radicand = u * v
            if isqrt(radicand) ** 2 == radicand:
                continue
            shift, denominator = 0, v
            p0, p1, q0, q1 = 0, 1, 1, 0
            convergents = set()
            while True:
                digit = (isqrt(radicand) + shift) // denominator
                p, q = digit * p1 + p0, digit * q1 + q0
                if q >= bound:
                    break
                if 1 <= p < bound:
                    convergents.add((q, p))
                p0, p1, q0, q1 = p1, p, q1, q
                shift = digit * denominator - shift
                denominator = (radicand - shift * shift) // denominator
            for y in range(1, bound):
                for z in range(1, bound):
                    if gcd(y, z) != 1:
                        continue
                    difference = u * y * y - v * z * z
                    if 0 < 4 * difference * difference < radicand:
                        near += 1
                        assert (y, z) in convergents, (u, v, y, z, difference)
            cases += 1
    base = Path(__file__).resolve().parent
    report = {
        "scope": "Independent finite check of completeness of the close primitive convergent enumeration, no asymptotic inference from fixtures",
        "arm_pairs": cases,
        "coordinate_bound_exclusive": bound,
        "near_pairs_checked": near,
        "result": "all included",
        "raw_note_sha256": hashlib.sha256(
            (base / "raw-square-interval-cross-term-bounds.md").read_bytes()
        ).hexdigest(),
    }
    (base / "raw-close-convergent-check-2026-12-07.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    return report


if __name__ == "__main__":
    print(json.dumps(check()))
