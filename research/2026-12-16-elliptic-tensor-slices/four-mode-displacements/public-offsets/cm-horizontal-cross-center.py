"""Test two arithmetic eight-curve sections starting from a decimal modulus."""

import argparse
import hashlib
import json
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path
from time import perf_counter

from flint import fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "cm-horizontal-eight-curve-window.py"))
OFFSETS = tuple(6000 + 17 * i for i in range(8))


def right_sections(ring):
    x = ring.gen()
    num, den, guards = ring(0), ring(1), ring(1)
    for offset in OFFSETS:
        j = x + offset
        # From k=j/(j-1728) and x(2P)=4+14k+9k^2/4.
        b = 4 * (j - 1728)**2
        a = 16 * (j - 1728)**2 + 56 * j * (j - 1728) + 9 * j**2
        guards *= j * (j - 1728)
        num, den = num * b + den * a, den * b
        if offset == OFFSETS[0]:
            first = (a, b)
    return {"doubled_unary": first, "doubled_eight": (num, den)}, guards


def invert_units(values, n):
    prefix = [1]
    for value in values:
        prefix.append(prefix[-1] * value % n)
    inverse = pow(prefix[-1], -1, n)
    result = [0] * len(values)
    for j in reversed(range(len(values))):
        result[j] = inverse * prefix[j] % n
        inverse = inverse * values[j] % n
    return result


def run(n):
    if gcd(n, 6) != 1:
        raise ValueError("The pilot domain is coprime to 6.")
    ring = fmpz_mod_poly_ctx(n)
    disc, coords = BASE["source"](n, ring)
    char = BASE["build_characteristic"](n, ring, coords["H"])
    left = {}
    for model, coordinate in [("original", "x"), ("doubled", "doubled_x")]:
        left[model + "_unary"] = char(coords[coordinate])
        traces = coords[model]
        subsets = (char(sum((traces[i] for i in subset), ring(0)))
                   for subset in combinations(range(8), 4))
        left[model + "_eight"] = BASE["product_tree"](subsets, ring)
    right, guard = right_sections(ring)
    evaluate = BASE["fast_window"](n, ring)
    rows = []
    for center in (0, isqrt(n)):
        start = center - 4096
        guard_values = evaluate(guard, start)
        good, exceptions = [], []
        for j, value in enumerate(guard_values):
            d = gcd(value, n)
            if d == 1:
                good.append(j)
            else:
                local = {gcd(n, start + j + k - s) for k in OFFSETS for s in (0, 1728)}
                exceptions.append([start + j, str(d), [str(v) for v in sorted(local) if v > 1]])
        points = {
            "original_eight": [(8 * (start + j) + sum(OFFSETS)) % n for j in good],
            "original_unary": [(start + j + OFFSETS[0]) % n for j in good],
        }
        for name, (num, den) in right.items():
            numerators = evaluate(num, start)
            denominators = evaluate(den, start)
            inv = invert_units([denominators[j] for j in good], n)
            points[name] = [numerators[j] * d % n for j, d in zip(good, inv)]
        # Independently reconstruct the actual tangent from each marked point.
        for j in (0, len(good)//2, len(good)-1) if good else ():
            tangent_x = []
            for offset in OFFSETS:
                invariant = start + good[j] + offset
                k = invariant * pow(invariant-1728, -1, n) % n
                f = 8 * (1-k) % n
                px, py, a = 2*f % n, f*f % n, -3*k*f*f % n
                assert (py**2 - px**3 - a*px + 2*k*f**3) % n == 0
                slope = (3*px**2 + a) * pow(2*py, -1, n) % n
                tangent_x.append((slope**2 - 2*px) % n)
            assert tangent_x[0] == points["doubled_unary"][j]
            assert sum(tangent_x) % n == points["doubled_eight"][j]
        outcomes = {}
        for name, polynomial in left.items():
            hits = []
            for lo in range(0, len(good), 512):
                pts = points[name][lo:lo+512]
                values = list(map(int, polynomial.multipoint_evaluate(pts)))
                if gcd(prod(values), n) == 1:
                    continue
                for k, value in enumerate(values):
                    d = gcd(value, n)
                    if d > 1:
                        assert n % d == 0 and int(polynomial(pts[k])) == value
                        hits.append([start + good[lo+k], str(d)])
            outcomes[name] = hits
        rows.append({"center": str(center), "regular_addresses": len(good),
                     "setup": exceptions, "hits": outcomes})
    return {"n": str(n), "D": disc, "windows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    args = parser.parse_args()
    clock = perf_counter()
    try:
        output = run(args.n)
    except BASE["NonunitGuard"] as error:
        assert error.divisor > 1 and args.n % error.divisor == 0
        output = {"n": str(args.n), "setup": error.name, "gcd": str(error.divisor)}
    output["seconds"] = round(perf_counter() - clock, 3)
    for name, path in [("program", Path(__file__)), ("protocol", HERE / "cm-horizontal-cross-center-protocol.md")]:
        output[name + "_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    print(json.dumps(output))
