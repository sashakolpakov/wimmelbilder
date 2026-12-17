"""Run the Gaussian endomorphism section from one decimal modulus on stdin."""
import json
import math
import sys
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx

GEOMETRY = run_path(str(Path(__file__).with_name("bielliptic-prescribed-bsgs.py")))
WIDTH = 1024
CLOCK = math.lcm(*range(1, 2049))


def search(n, ordinate):
    a = (ordinate**2 - 1) % n
    row = {"n": str(n), "y": ordinate, "width": WIDTH, "stage1_bound": 2048}
    divisor = math.gcd(n, 6*a)
    if divisor != 1:
        row.update(stage="discriminant", gcd=str(divisor))
        return row
    mod = fmpz(n)
    curve = (fmpz(0), fmpz(a), fmpz(0))
    try:
        step = GEOMETRY["scale"]((fmpz(1), fmpz(ordinate)), CLOCK, curve, mod)
        row["contracted_point"] = None if step is None else [str(x) for x in step]
        indices = {}
        point = step
        for k in range(1, WIDTH+1):
            if point is not None:
                x, y = point
                if (y*y - x*(x*x+a)) % n:
                    raise ArithmeticError("point outside the selected curve")
                indices.setdefault(int(x), k)
            if k < WIDTH:
                point = GEOMETRY["add"](point, step, curve, mod)
    except GEOMETRY["Guard"] as exc:
        divisor = int(exc.args[0])
        assert 1 < divisor < n and n % divisor == 0
        row.update(stage="point arithmetic", gcd=str(divisor))
        return row
    xs = list(indices)
    row["distinct_finite_abscissas"] = len(xs)
    if not xs:
        row.update(stage="simultaneous identity", gcd=str(n))
        return row
    ring = fmpz_mod_poly_ctx(n)
    polynomial = GEOMETRY["product"]([ring([x, 1]) for x in xs])
    evaluations = polynomial.multipoint_evaluate(xs)
    residue = fmpz(1)
    for value in evaluations:
        residue = residue*int(value) % mod
    divisor = math.gcd(int(residue), n)
    row.update(stage="elliptic section", gcd=str(divisor))
    if divisor != 1:
        for x, value in zip(xs, evaluations):
            if math.gcd(int(value), n) == 1:
                continue
            for other in xs:
                leaf = math.gcd(x+other, n)
                if 1 < leaf < n:
                    row.update(gcd=str(leaf), witness=[indices[x], indices[other]])
                    assert n % leaf == 0
                    return row
    return row


if __name__ == "__main__":
    t = process_time()
    row = search(int(sys.stdin.readline()), int(sys.argv[1]))
    row["cpu_seconds"] = process_time()-t
    print(json.dumps(row))
