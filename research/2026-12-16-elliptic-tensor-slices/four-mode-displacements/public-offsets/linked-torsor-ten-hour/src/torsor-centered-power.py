"""Axis-centered multiplication, checked against the elliptic division polynomial."""
import json
import sys
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
from time import process_time

HERE = Path(__file__).resolve().parent
JUMP = run_path(str(HERE / "torsor-coordinate-jump.py"))
WALK = JUMP["WALK"]
EXPONENT = lcm(*range(1, 257, 2))


def solve(n, b, d, x, y):
    c = (d - b*x*x - y*y + x*x*y*y) * pow(x*y, -1, n) % n
    A, C = JUMP["jacobian_curve"](n, 1, b, c, d)
    guard = gcd(A*A - 4*C, n)
    if guard > 1:
        return {"discriminant_gcd": guard}
    X, Y = JUMP["phi"]((x, y), 1, b, c, n)
    BX, BY = 4*d % n, 4*c*d % n

    def multiply(u, v):
        at, _ = JUMP["multiplier"](n, A, C, u, v)
        return at(EXPONENT)

    u, v, w = multiply(X, Y)
    h, j, k = multiply(BX, BY)
    same_x = gcd(n, u)
    same_y = gcd(n, u*k*k-h*w*w, v*k**3-j*w**3)
    y_on_x_program = gcd(n, u-BX*w*w, v-BY*w**3)
    native_scalar = gcd(n, w)

    # Translate the initial affine point by rational 2-torsion as an independent check.
    inv = pow(X, -1, n)
    _, _, translated_den = multiply(C*inv % n, -C*Y*inv**2 % n)
    assert same_x == gcd(n, translated_den)
    assert all(g < n and n % g == 0 for g in (same_x, same_y, y_on_x_program))
    return {"x_center": same_x, "y_center": same_y,
            "y_on_x_program": y_on_x_program, "scalar_infinity": native_scalar}


def experiment(cohorts):
    result = {"odd_exponent": EXPONENT, "bound": 256}
    for cohort, rows in cohorts:
        start = process_time()
        observations = []
        for name, n in rows:
            trials = []
            for seed in WALK["SEEDS"]:
                b, d, x, y, setup = WALK["program"](n, seed)
                trials.append({"seed": seed, "generation_gcds": setup, **solve(n, b, d, x, y)})
            observations.append({"name": name, "n": n, "trials": trials})
        result[cohort] = {"rows": observations, "cpu_seconds": process_time()-start}
    return result


def grade(source):
    """Verify the saved small factors first, then price the literal conditional start."""
    result = {}
    for cohort in ("first", "repeat"):
        local_checks = total_hits = 0
        predicted_hits = Fraction(0)
        for record in source[cohort]["rows"]:
            n = record["n"]
            factor = next(t["x_center"] for t in record["trials"]
                          if 1 < t.get("x_center", 1) < n)
            assert n % factor == 0
            for trial in record["trials"]:
                if "x_center" not in trial:
                    continue
                b, d, x, y, _ = WALK["program"](n, trial["seed"])
                c = (d-b*x*x-y*y+x*x*y*y)*pow(x*y, -1, n) % n
                for r in (factor, n//factor):
                    A, C = JUMP["jacobian_curve"](r, 1, b, c, d)
                    squares = {v*v % r for v in range(1, r)}
                    order = 1 + sum(1 if (s := (j**3+A*j*j+C*j) % r) == 0
                                    else 2*int(s in squares) for j in range(r))
                    exponent = EXPONENT % order
                    image = set()
                    for i in range(1, r):
                        for j in range(1, r):
                            if ((1-i*i)*j*j+c*i*j+b*i*i-d) % r == 0:
                                image.add(JUMP["phi"]((i, j), 1, b, c, r))
                    target = (0, 0)
                    to_target = {z for z in image
                                 if JUMP["field_scale"](exponent, z, A, C, r) == target}
                    assert not to_target or d % r in squares
                    actual = JUMP["phi"]((x % r, y % r), 1, b, c, r)
                    assert (actual in to_target) == (trial["x_center"] % r == 0)
                    predicted_hits += Fraction(len(to_target), len(image))
                    total_hits += actual in to_target
                    local_checks += 1
        result[cohort] = {"native_checks": local_checks,
                          "true_axis_hits_over_seeds": total_hits,
                          "sum_conditional_expected_hits": float(predicted_hits)}
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--grade"]:
        print(json.dumps(grade(json.loads(Path(__file__).with_suffix(".json").read_text())), indent=2))
    elif sys.argv[1:] == ["--holdout"]:
        table = WALK["CM"].parent / "kummer-section-ranks/generated-balanced-72/moduli.tsv"
        moduli = dict(line.split() for line in table.read_text().splitlines())
        labels = [f"g{i}" for i in range(12, 24)]
        rows = [(label, int(moduli[label])) for label in labels]
        print(json.dumps(experiment([("sixteen_bit_factors", rows)]), indent=2))
    else:
        print(json.dumps(experiment(WALK["cohorts"]()), indent=2))
