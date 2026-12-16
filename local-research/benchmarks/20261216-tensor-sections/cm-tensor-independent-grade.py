"""Independently check the nine CM norm representations on the solved controls."""

from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
import json

from flint import fmpz


HERE = Path(__file__).resolve().parent
ABS_DISCRIMINANTS = (3, 4, 7, 8, 11, 19, 43, 67, 163)


def traces(prime, d):
    if pow(-d, (prime - 1) // 2, prime) != 1:
        return set()
    root = int(fmpz(-d).sqrtmod(prime))

    def inner(left, right):
        return left[0] * right[0] + d * left[1] * right[1]

    a, b = (prime, 0), (root, 1)
    while True:
        if inner(b, b) < inner(a, a):
            a, b = b, a
        ab, aa = inner(a, b), inner(a, a)
        if 2 * abs(ab) <= aa:
            break
        nearest = (abs(ab) + aa // 2) // aa
        if ab < 0:
            nearest = -nearest
        b = (b[0] - nearest * a[0], b[1] - nearest * a[1])

    # Every nonzero lattice norm is a positive multiple of prime. In the
    # reduced basis the component of b perpendicular to a has squared length
    # at least 3*prime/4. A vector of norm 4*prime thus has |j|<=2 and
    # |i|<=2+|j|/2<=3. Negating the second coordinate covers the other root.
    result = set()
    for i in range(-3, 4):
        for j in range(-2, 3):
            v = (i * a[0] + j * b[0], i * a[1] + j * b[1])
            if inner(v, v) == 4 * prime:
                result.add(v[0])
    assert result
    return result


def main():
    keys = json.loads((HERE / "bielliptic-horizontal-grading-keys.json").read_text())
    manifest = json.loads((HERE / "cf-qr-multiplier-panel-inputs.json").read_text())
    rows = [entry for entry in manifest if entry["cohort"] == "solved"]
    reference = json.loads((HERE / "cm-tensor-image-frontier.json").read_text())
    smooth = lcm(*range(1, 4097))
    total = Fraction()
    fields_checked = 0
    for row, ref in zip(rows, reference["rows"], strict=True):
        n = int(row["n"])
        p, q = sorted(map(int, keys[row["n"]]))
        assert p * q == n
        power = ((n * n - 1) * smooth) << (n.bit_length() + 1)
        best = []
        for prime in (p, q):
            local = {0}
            for d in ABS_DISCRIMINANTS:
                local.update(traces(prime, d))
                fields_checked += 1
            assert len(local) == ref["order_counts"][len(best)]
            orders = [prime + 1 - t for t in local]
            best.append(min(order // gcd(order, power * gcd(power, prime - 1))
                            for order in orders))
        assert list(map(int, ref["best_image_lower"])) == best
        total += min(Fraction(1), (1 << 25) * sum(Fraction(1, value) for value in best))
    print(json.dumps({"field_prime_pairs": fields_checked, "moduli": len(rows),
                      "signed_sums_per_modulus": 1 << 25,
                      "total_probability_upper": float(total)}, indent=2))


if __name__ == "__main__":
    main()
