"""Grade the sealed horizontal section and evaluate the doubled Kummer section."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import gcd
from pathlib import Path
from time import monotonic

from flint import fmpz_mod_poly_ctx, fmpz_poly


PRIMARY_HASH = "979fad574e2eaddd4528d42bfa6f9cc80f17c13749a669f172a3625db940ca1e"
PROTOCOL_HASH = "39771d93c3ac9cce7e47113f4497919e72b30d1c9109e57582929abbb3cc5a4b"
HERE = Path(__file__).resolve().parent


def check(row):
    n, h, t = int(row["n"]), row["class_number"], int(row["scalar"])
    width = row["subset_size"]
    ring = fmpz_mod_poly_ctx(n)
    H = ring(list(map(int, row["H"])))
    S = ring(list(map(int, row["neighbor_sum"])))
    P = ring(list(map(int, row["neighbor_product"])))
    x, zero, one = ring.gen(), ring(0), ring(1)
    integral_H = fmpz_poly([int(c) for c in H])
    out = {"label": row["label"], "n": str(n), "h": h, "D": row["D"], "scalar": str(t),
           "subset_size": width, "guards": {}, "proper_divisions": []}

    def mul(a, b):
        return a.mul_mod(b, H)

    def norm_gcd(a):
        lift = fmpz_poly([int(c) for c in a])
        return gcd(int(integral_H.resultant(lift)), n)

    def record(g, stage):
        if 1 < g < n:
            cofactor, remainder = divmod(n, g)
            assert remainder == 0
            out["proper_divisions"].append([stage, str(g), str(cofactor)])

    def evaluate_at(poly, point):
        left, right = zero, zero
        a, b = point
        for coeff in reversed(list(poly)):
            cross = mul(right, b)
            left, right = (mul(left, a) - mul(cross, P) + int(coeff),
                           mul(left, b) + mul(right, a) + mul(cross, S))
        return left, right

    points = [(x, zero), (zero, one)]
    for j in range(1, h + 1):
        u, v = evaluate_at(S, points[j])
        a, b = points[j - 1]
        points.append((u - a, v - b))
    assert points[h:h+2] == points[:2]

    def traces(poly):
        result = []
        for a in range(1, (h+1)//2):
            u, v = evaluate_at(poly, points[a])
            ur, vr = evaluate_at(poly, points[h-a])
            assert (ur, vr) == (u + mul(v, S), -v)
            result.append(u + ur)
        return result

    def digest(items):
        tables = [[str(int(item[k])) for k in range(h)] for item in items]
        return sha256(json.dumps(tables, separators=(",", ":")).encode()).hexdigest()

    def check_product(terms, stage):
        combined = one
        for _, term in terms:
            combined = mul(combined, term)
        g = norm_gcd(combined)
        result = {"terms": len(terms), "gcd": str(g)}
        record(g, stage)
        if g != 1:
            matches = []
            for label, term in terms:
                divisor = norm_gcd(term)
                if divisor != 1:
                    matches.append([label, str(divisor)])
                    record(divisor, stage + " constituent")
            result["nonunit_constituents"] = matches
        return result

    def collision_grade(values, stage):
        indices = tuple(range(len(values)))
        terms = []
        for weight in range(1, min(width, len(values) - width) + 1):
            partials = {choice: sum((values[j] for j in choice), zero)
                        for choice in combinations(indices, weight)}
            for positive, value in partials.items():
                for negative in combinations([i for i in indices if i not in positive], weight):
                    if positive[0] < negative[0]:
                        terms.append(([positive, negative], value - partials[negative]))
        assert len(terms) == {11: 25, 17: 553}[h]
        return check_product(terms, stage)

    original = traces(x)
    assert digest(original) == row["trace_digest"]
    out["original_collision"] = collision_grade(original, "original collision")

    for name, g in (("2", gcd(2, n)), ("3", gcd(3, n)), ("j", gcd(int(H(0)), n)),
                    ("j-1728", gcd(int(H(1728)), n))):
        out["guards"][name] = str(g)
        record(g, name)
    if any(value != "1" for value in out["guards"].values()):
        return {**out, "status": "singular guard"}

    quotient, rem = divmod(H, x - 1728)
    denominator_inverse = quotient * (-pow(int(rem[0]), -1, n))
    assert mul(x-1728, denominator_inverse) == one
    k = mul(x, denominator_inverse)
    f = 8 - 8*k
    xp = 2*f
    yp = mul(f, f)
    a_twist = -3*mul(k, yp)
    b_twist = -2*mul(mul(k, yp), f)
    xp2 = mul(xp, xp)
    yp2 = mul(yp, yp)
    assert yp2 == mul(xp2, xp) + mul(a_twist, xp) + b_twist
    image = 4 + 14*k + (9*pow(4, -1, n))*mul(k, k)
    tangent_top = 3*xp2 + a_twist
    assert mul(4*yp2, image + 2*xp) == mul(tangent_top, tangent_top)
    # Since f=-13824/(x-1728), f and the tangent denominator are units.
    assert mul(f, x - 1728) == ring(-13824)
    out["point_and_duplication_checked"] = True
    transformed = traces(image)
    all_sites = [evaluate_at(image, vertex) for vertex in points[:h]]
    constant_trace = sum((coordinates[0] for coordinates in all_sites), zero)
    assert constant_trace.degree() <= 0
    assert sum((coordinates[1] for coordinates in all_sites), zero) == zero
    assert image + sum(transformed, zero) == constant_trace
    out["doubled_trace_digest"] = digest(transformed)
    subsets = [(choice, t - sum((transformed[i] for i in choice), zero))
               for choice in combinations(range(len(transformed)), width)]
    out["tensor"] = check_product(subsets, "doubled tensor")
    out["trace_unary"] = check_product([(i, t - val) for i, val in enumerate(transformed)],
                                       "doubled trace unary")
    out["base_unary"] = check_product([(0, t - image)], "doubled base unary")
    out["doubled_collision"] = collision_grade(transformed, "doubled collision")
    return {**out, "status": "checked"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("h", type=int, choices=(11, 17))
    args = parser.parse_args()
    raw = (HERE / "cm-horizontal-orbit-section.jsonl").read_bytes()
    assert sha256(raw).hexdigest() == PRIMARY_HASH
    assert sha256((HERE / "cm-horizontal-kummer-extension-protocol.md").read_bytes()).hexdigest() == PROTOCOL_HASH
    rows = [json.loads(line) for line in raw.splitlines()[1:]]
    row, = (r for r in rows if r["label"] == args.label and r["class_number"] == args.h)
    start = monotonic()
    report = check(row)
    report["elapsed_seconds"] = monotonic() - start
    print(json.dumps(report, separators=(",", ":")))


if __name__ == "__main__":
    main()
