"""Coupled tensor sections on one point and its three 2-isogeny images."""

import argparse
import importlib
import json
import math
import time

bench = importlib.import_module("miller-product-sections")


def double(pt, curve, n, found):
    x, y = pt
    a, b = curve
    bench.require_unit(2*y, n, found, "linked doubling")
    slope = (3*x*x+2*a*x+b) * pow(2*y, -1, n) % n
    xx = (slope*slope-a-2*x) % n
    return (xx, (slope*(x-xx)-y) % n), slope


def on_curve(pt, curve, n):
    x, y = pt
    a, b = curve
    return (y*y - x*(x*x+a*x+b)) % n == 0


def multiples(p, curve, n, found):
    points = {1:p, 2:double(p, curve, n, found)[0]}
    x, y = p
    for i in range(3, 82):
        u, v = points[i-1]
        bench.require_unit(x-u, n, found, "shared-point addition")
        slope = (y-v)*pow(x-u, -1, n) % n
        xx = (slope*slope-curve[0]-u-x) % n
        points[i] = (xx, (slope*(u-xx)-v) % n)
    return points


def quotient(point, roots, s, n, found):
    other = [r for r in roots if r != s]
    a = 2*s - sum(other)
    b = math.prod(s-r for r in other)
    x, y = point
    x = (x-s) % n
    bench.require_unit(x, n, found, "isogeny kernel")
    inv = pow(x, -1, n)
    image = ((x+a+b*inv) % n, y*(1-b*inv*inv) % n)
    curve = (-2*a % n, (a*a-4*b) % n)
    assert on_curve(image, curve, n)
    return image, curve


def miller(p, q, curve, n, found):
    assert on_curve(p, curve, n) and on_curve(q, curve, n)
    current, f, first = p, 1, None
    for _ in range(11):
        (xx, yy), slope = double(current, curve, n, found)
        x, y = current
        line = (q[1]-y-slope*(q[0]-x)) % n
        vertical = (q[0]-xx) % n
        bench.require_unit(line, n, found, "linked tangent")
        bench.require_unit(vertical, n, found, "linked vertical")
        f = f*f*line*pow(vertical, -1, n) % n
        if first is None:
            first = f
        current = xx, yy
    return f*pow(first, -2047, n) % n


def linked_values(n, found):
    for attempt in range(128):
        u, v, a = (bench.draw(n, "linked-isogeny", attempt, j) for j in range(3))
        try:
            bench.require_unit(u*(u-a), n, found, "construct linked point")
            b = (u-v*v*pow(u*(u-a), -1, n)) % n
            bench.require_unit(a*b*(a-b), n, found, "distinct torsion")
            roots = (0, a, b)
            base = (-(a+b) % n, a*b % n)
            points = multiples((u,v), base, n, found)
            values = []
            for s in (None, *roots):
                for i in range(1, 7):
                    p, q, curve = points[i], points[69+2*i], base
                    if s is not None:
                        p, curve = quotient(p, roots, s, n, found)
                        q, _ = quotient(q, roots, s, n, found)
                    values.append(miller(p, q, curve, n, found))
            return values, attempt
        except bench.BadChart:
            continue
    raise RuntimeError("no regular linked bank after 128 attempts")


def run(row):
    n = int(row["n"])
    found = []
    start = time.process_time()
    wall = time.monotonic()
    raw, attempt = linked_values(n, found)
    power = (n-1)*bench.SMOOTH
    vals = [pow(v, power, n) for v in raw]
    single = next((g for v in vals if 1 < (g := math.gcd(v-1, n)) < n), None)
    answer = bench.search(n, vals)
    record = dict(row, **answer, attempt=attempt, distinct_values=len(set(vals)), setup_factor=found,
                  single_factor=str(single) if single else None, cpu=time.process_time()-start,
                  wall=time.monotonic()-wall)
    if row["cohort"] == "matched":
        start = time.process_time()
        ctrl_found = []
        vals = [pow(bench.unit_lane(n, 11, i, ctrl_found), power, n) for i in range(24)]
        record["matched_units"] = dict(bench.search(n, vals), setup=ctrl_found, cpu=time.process_time()-start)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohort", required=True)
    args = parser.parse_args()
    if args.cohort.startswith("small"):
        rows = bench.small_panel()
    elif args.cohort == "matched":
        rows = json.loads((bench.ROOT / "six-isogeny-neighbor-inputs.json").read_text())
    else:
        rows = json.loads(bench.MANIFEST.read_text())
    selected = [r for r in rows if r["cohort"] == args.cohort]
    assert selected
    for row in selected:
        print(json.dumps(run(row)), flush=True)
