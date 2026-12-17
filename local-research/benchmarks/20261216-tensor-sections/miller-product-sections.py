"""Modulus-only Miller section search. Run with the python-flint environment."""

import argparse
import hashlib
import json
import math
import time
from pathlib import Path

from flint import fmpz, fmpz_mod_poly_ctx


ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "cf-qr-multiplier-panel-inputs.json"
SMOOTH = math.lcm(*range(1, 65))


def draw(n, *labels):
    data = "|".join(map(str, (n, *labels))).encode()
    raw = hashlib.shake_256(data).digest((n.bit_length() + 128 + 7) // 8)
    return int.from_bytes(raw, "big") % n


def small_panel():
    rows = []
    for bits in (17, 22, 27):
        lower = 1 << (bits - 1)
        for index in range(8):
            primes = []
            for slot in range(2):
                attempt = 0
                while True:
                    seed = draw(lower, "miller-product-controls-v1", index, slot, attempt)
                    candidate = int(fmpz(lower + seed).next_prime()) if hasattr(fmpz, "next_prime") else lower + seed
                    while not fmpz(candidate).is_prime():
                        candidate += 1
                    if candidate < 2 * lower and candidate not in primes:
                        primes.append(candidate)
                        break
                    attempt += 1
            rows.append(dict(label=f"small-{bits}-{index}", cohort=f"small-{bits}", n=str(math.prod(primes))))
    return rows


class BadChart(Exception):
    pass


def require_unit(value, n, found, where):
    g = math.gcd(value, n)
    if 1 < g < n and not found:
        found.append(dict(factor=str(g), where=where))
    if g != 1:
        raise BadChart


def curve_lane(n, index, found):
    for attempt in range(128):
        xp, yp, xq, yq = (draw(n, "curve", index, attempt, i) for i in range(4))
        try:
            require_unit(xq - xp, n, found, "abscissa")
            a = ((yq*yq - xq**3 - yp*yp + xp**3) * pow(xq-xp, -1, n)) % n
            b = (yp*yp - xp**3 - a*xp) % n
            require_unit(4*a**3 + 27*b*b, n, found, "discriminant")
            x, y, f = xp, yp, 1
            values = {}
            for depth in range(1, 12):
                require_unit(2*y, n, found, "doubling")
                slope = (3*x*x + a) * pow(2*y, -1, n) % n
                xx = (slope*slope-2*x) % n
                yy = (slope*(x-xx)-y) % n
                vertical = (xq-xx) % n
                line = (yq-y-slope*(xq-x)) % n
                require_unit(vertical, n, found, "vertical")
                require_unit(line, n, found, "tangent")
                f = (f*f % n) * line % n * pow(vertical, -1, n) % n
                x, y = xx, yy
                if depth in (1, 5, 11):
                    assert (y*y-x**3-a*x-b) % n == 0
                    values[depth] = f
            return values
        except BadChart:
            continue
    raise RuntimeError(f"could not build curve {index}")


def unit_lane(n, stage, index, found):
    for attempt in range(128):
        val = draw(n, "unit", stage, index, attempt)
        try:
            require_unit(val, n, found, "unit draw")
            return val
        except BadChart:
            continue
    raise RuntimeError("unit sampling")


def half_products(values, n, first_fixed, negate):
    sign = -1 if negate else 1
    pairs = {1: 0}
    for j, value in enumerate(values):
        pos = pow(value, sign, n)
        neg = pow(value, -sign, n)
        updated = {}
        for prev, mask in pairs.items():
            updated[prev * pos % n] = mask | (1 << j)
            if not (first_fixed and j == 0):
                updated[prev * neg % n] = mask
        pairs = updated
    return pairs


def search(n, vals):
    k = len(vals)
    mid = k // 2
    left = half_products(vals[:mid], n, True, False)
    right = half_products(vals[mid:], n, False, True)
    ring = fmpz_mod_poly_ctx(n)
    polys = [ring([-x, 1]) for x in left]
    while len(polys) > 1:
        nxt = [a*b for a, b in zip(polys[::2], polys[1::2])]
        if len(polys) % 2:
            nxt.append(polys[-1])
        polys = nxt
    polynomial = polys[0]
    keys = list(right)
    residues = [int(v) for v in polynomial.multipoint_evaluate(keys)]
    identical = [i for i, x in enumerate(keys) if x in left]
    if identical:
        graded = polynomial.derivative().multipoint_evaluate([keys[i] for i in identical])
        for i, value in zip(identical, graded):
            residues[i] = int(value)
    product = 1
    for v in residues:
        product = product * v % n
    result = dict(sections=1 << (k-1), distinct_comparisons=len(left)*len(right)-len(identical),
                  coincident_addresses=len(identical), factor=None)
    if math.gcd(product, n) == 1:
        return result
    for x, val in zip(keys, residues):
        if math.gcd(val, n) == 1:
            continue
        for y, lmask in left.items():
            g = math.gcd(x-y, n)
            if 1 < g < n:
                mask = lmask | (right[x] << mid)
                plus = math.prod(v for j, v in enumerate(vals) if mask >> j & 1)
                minus = math.prod(v for j, v in enumerate(vals) if not (mask >> j & 1))
                assert g == math.gcd(plus-minus, n) and n % g == 0
                result.update(factor=str(g), plus_mask=mask)
                return result
    raise ArithmeticError("nonunit batch without an individual proper gcd")


def run(row, invariant=False):
    n = int(row["n"])
    found = []
    start = time.process_time()
    curves = [curve_lane(n, i, found) for i in range(24)]
    out = dict(row, curve_setup_factor=found, setup_cpu=time.process_time()-start, stages=[])
    stages = ((24, 11, (n-1)*SMOOTH),) if invariant else ((20, 5, 1), (24, 11, (n-1)*SMOOTH))
    for k, depth, exponent in stages:
        for source in (("invariant",) if invariant else ("curve", "units")):
            t0 = time.process_time()
            wall = time.monotonic()
            unit_found = []
            if source == "invariant":
                raw = [c[depth] * pow(c[1], 1 - (1 << depth), n) % n for c in curves[:k]]
            elif source == "curve":
                raw = [c[depth] for c in curves[:k]]
            else:
                raw = [unit_lane(n, depth, i, unit_found) for i in range(k)]
            vals = [pow(v, exponent, n) for v in raw]
            single = next((g for v in vals if 1 < (g := math.gcd(v-1, n)) < n), None)
            answer = search(n, vals)
            out["stages"].append(dict(answer, k=k, depth=depth, source=source,
                                      single_factor=str(single) if single else None,
                                      unit_setup_factor=unit_found, cpu=time.process_time()-t0,
                                      wall=time.monotonic()-wall))
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--index", type=int)
    parser.add_argument("--invariant", action="store_true")
    args = parser.parse_args()
    assert hashlib.sha256(MANIFEST.read_bytes()).hexdigest() == "df06bf051015b07066b13ead23ccaac733358fcaefd40d7182fc20166420c002"
    rows = json.loads(MANIFEST.read_text())
    canonical = [line.split()[1] for line in (ROOT / "user-rsa-28-decimals.tsv").read_text().splitlines() if line.strip()]
    assert canonical == [r["n"] for r in rows if r["cohort"] == "hard"]
    if args.cohort.startswith("small"):
        rows = small_panel()
    selected = [r for r in rows if r["cohort"] == args.cohort]
    if args.index is not None:
        selected = [selected[args.index]]
    for row in selected:
        print(json.dumps(run(row, args.invariant)), flush=True)


if __name__ == "__main__":
    main()
