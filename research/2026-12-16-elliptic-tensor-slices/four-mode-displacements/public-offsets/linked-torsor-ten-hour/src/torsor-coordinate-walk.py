"""Modulus-only comparison of two involution walks with the same axis section."""
import csv
import hashlib
import json
import math
from pathlib import Path
from time import process_time

from flint import fmpz

HERE = Path(__file__).resolve().parent
CM = HERE.parents[1] / "cubic-reproducibility-audit" / "cm-control"
SEEDS = range(4)
HALF_STEPS = 64


def stream(n, seed):
    width = (n.bit_length() + 7) // 8 + 8
    ceiling = 256**width
    k = 0
    while True:
        key = f"torsor-axis-walk-v1/{n}/{seed}/{k}".encode()
        word = int.from_bytes(hashlib.shake_256(key).digest(width), "big")
        k += 1
        if word < ceiling - ceiling % n:
            yield word % n


def program(n, seed):
    words = stream(n, seed)
    setup = set()

    def choose(character=None):
        for value in words:
            g = math.gcd(value, n)
            if 1 < g < n:
                setup.add(g)
            if g == 1 and (character is None or fmpz(value).jacobi(n) == character):
                return value

    return choose(1), choose(-1), choose(), choose(), sorted(setup)


def walk(n, a, b, d, x, y):
    c = ((d - b*x*x - y*y + a*x*x*y*y) * pow(x*y, -1, n)) % n
    discriminant = c*c - 4*b if a == 0 else (c*c-4*(b+a*d))**2-64*a*b*d
    guard = math.gcd(discriminant, n)
    if guard > 1:
        return {"event": "singular", "gcd": guard, "step": 0}
    for step in range(1, HALF_STEPS + 1):
        vertical = step % 2 == 1
        den = (1-a*x*x if vertical else b-a*y*y) % n
        g = math.gcd(den, n)
        if g > 1:
            return {"event": "denominator", "gcd": g, "step": step}
        if vertical:
            y = (-y - c*x*pow(den, -1, n)) % n
        else:
            x = (-x - c*y*pow(den, -1, n)) % n
        assert ((1-a*x*x)*y*y + c*x*y + b*x*x - d) % n == 0
        gx, gy = math.gcd(x, n), math.gcd(y, n)
        if gx > 1 or gy > 1:
            g = next(g for g in (gx, gy) if 1 < g < n)
            assert n % g == 0
            return {"event": "axis", "gcd": g, "step": step,
                    "point": [x, y], "whole_intersection": x*y % n == 0}
    return {"event": "clear", "step": HALF_STEPS}


def cohorts():
    def load(path):
        return dict(csv.reader(path.read_text().splitlines(), delimiter="\t"))

    small = load(CM/"small.tsv")
    yield "first", [(f"case{i:02d}", int(small[f"case{i:02d}"])) for i in range(18)]
    yield "repeat", [(f"case{i:02d}", int(small[f"case{i:02d}"])) for i in range(18, 36)]
    yield "large", [
        ("balanced-0", int(load(HERE/"elliptic-large-balanced.tsv")["balanced-0"])),
        ("issued-470", int(load(CM/"large.tsv")["issued-470"])),
    ]


def run():
    output = {"protocol": {"seeds": list(SEEDS), "half_steps": HALF_STEPS,
                           "a": [0, 1], "first_axis_or_guard_ends_each_walk": True}}
    for cohort, rows in cohorts():
        start = process_time()
        records = []
        for name, n in rows:
            trials = []
            for seed in SEEDS:
                b, d, x, y, setup = program(n, seed)
                trials.append({"seed": seed, "generation_gcds": setup,
                               "conic": walk(n, 0, b, d, x, y),
                               "genus_one": walk(n, 1, b, d, x, y)})
            records.append({"name": name, "n": n, "trials": trials})
        output[cohort] = {"rows": records, "cpu_seconds": process_time()-start}
    return output


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
