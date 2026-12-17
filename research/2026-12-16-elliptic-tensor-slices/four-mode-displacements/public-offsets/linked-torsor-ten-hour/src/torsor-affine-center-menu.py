"""Compare 64 axis-coset centers on the same modulus-only elliptic program."""
import argparse
from collections import Counter
from hashlib import sha256, shake_256
from itertools import combinations
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "torsor-centered-power.py"))
WALK, JUMP, M = BASE["WALK"], BASE["JUMP"], BASE["EXPONENT"]
WIDTH = 64
PAIR_INDICES = tuple(combinations(range(4), 2))
FRESH_ROWS = 32
BIT_WIDTHS = (24, 29, 32)


def quartic(P, n):
    x, y, z = P
    zz = z*z % n
    return x*x % n, x*zz % n, y*z % n, zz*zz % n


def translate_T(coord, C, n):
    a, b, c, d = coord
    return C*C*d % n, C*b % n, -C*c % n, a


def projective_gcd(P, Q, n):
    return gcd(n, *(P[i]*Q[j] - P[j]*Q[i] for i, j in PAIR_INDICES))


def run_model(n, b, d, x, y, exponent=M):
    c = (d-b*x*x-y*y+x*x*y*y)*pow(x*y, -1, n) % n
    A, C = JUMP["jacobian_curve"](n, 1, b, c, d)
    guard = gcd(A*A-4*C, n)
    if guard > 1:
        return {"discriminant_gcd": guard}
    B = (4*d % n, 4*c*d % n)
    Z = JUMP["phi"]((x, y), 1, b, c, n)
    at_z, budget_z = JUMP["multiplier"](n, A, C, *Z)
    at_b, budget_b = JUMP["multiplier"](n, A, C, *B)
    V = quartic(at_z(exponent), n)
    V_plus_T = translate_T(V, C, n)
    u, v, w = at_b(exponent)
    # In the rescaled model the affine point (u,v) represents [m]B. Where
    # w=0 it is a smooth point of the cusp y²=x³: the numerator of [j]x is
    # u^(j²) there for j>0. Unscaling by w thus correctly returns infinity.
    ww = w*w % n
    multiples, budget_j = JUMP["multiplier"](n, A*ww % n, C*ww*ww % n, u, v)
    hits = []
    for j in range(WIDTH):
        U, Vj, W = multiples(j)
        right = quartic((U, Vj, W*w % n), n)
        g = projective_gcd(V if j % 2 else V_plus_T, right, n)
        if g != 1:
            assert n % g == 0
            hits.append([j, g])
    return {"centers_tested": WIDTH, "hits": hits,
            "division_states": [budget_z(), budget_b(), budget_j()]}


def solve(n, seed):
    b, d, x, y, setup = WALK["program"](n, seed)
    row = run_model(n, b, d, x, y)
    assert all(1 < g < n for _, g in row.get("hits", []))
    return {"seed": seed, "generation_gcds": setup, **row}


def fresh_prime(bits, row, role, excluded=None):
    for trial in range(20000):
        key = f"torsor-affine-center-menu-v1/{bits}/{row}/{role}/{trial}".encode()
        word = int.from_bytes(shake_256(key).digest((bits+7)//8), "big")
        candidate = (word % (1 << (bits-1))) | (1 << (bits-1)) | 1
        if candidate != excluded and fmpz(candidate).is_prime():
            return candidate
    raise RuntimeError("prime sampling exhausted")


def public_inputs():
    for cohort, rows in WALK["cohorts"]():
        if cohort != "large":
            for label, n in rows:
                yield cohort, label, n
    large = json.loads((HERE/"six-isogeny-neighbor-inputs.json").read_text())
    for i in (0, 9, 18, 27):
        for cohort in ("solved", "hard", "matched"):
            row = [r for r in large if r["cohort"] == cohort][i]
            yield cohort, row["label"], int(row["n"])
    for bits in BIT_WIDTHS:
        for row in range(FRESH_ROWS):
            p = fresh_prime(bits, row, 0)
            q = fresh_prime(bits, row, 1, excluded=p)
            yield f"fresh-{bits}", f"fresh-{bits}-{row:02d}", p*q


def field_matches(r, b, d, x, y, exponent):
    b, d, x, y = (u % r for u in (b, d, x, y))
    c = (d-b*x*x-y*y+x*x*y*y)*pow(x*y, -1, r) % r
    A, C = JUMP["jacobian_curve"](r, 1, b, c, d)
    B, T = (4*d % r, 4*c*d % r), (0, 0)
    Z = JUMP["phi"]((x, y), 1, b, c, r)
    delta = JUMP["field_add"](B, T, A, C, r)
    A_j = T
    # Independent affine scalar arithmetic on the actual difference for all j.
    out = []
    for j in range(WIDTH):
        minus = JUMP["field_neg"](A_j, r)
        diff = JUMP["field_add"](Z, minus, A, C, r)
        if JUMP["field_scale"](exponent, diff, A, C, r) is None:
            out.append(j)
        A_j = JUMP["field_add"](A_j, delta, A, C, r)
    return out


def self_test():
    models = checks = 0
    for r in (5, 7, 11, 13, 17, 23, 31):
        for k in range(1, r):
            data = [1+(int.from_bytes(sha256(f"torsor-test/{r}/{k}/{i}".encode()).digest(), "big") % (r-1))
                    for i in range(4)]
            for m in (1, 15, 105, M):
                result = run_model(r, *data, exponent=m)
                if "discriminant_gcd" in result:
                    continue
                expected = field_matches(r, *data, m)
                assert result["hits"] == [[j, r] for j in expected]
                models += 1
                checks += WIDTH
    return {"prime_models_and_clocks": models, "native_center_checks": checks}


def benchmark():
    summary, records = {}, []
    for cohort, label, n in public_inputs():
        before = process_time()
        trials = [solve(n, s) for s in range(4)]
        counts = summary.setdefault(cohort, Counter())
        counts["inputs"] += 1
        counts["seeds"] += len(trials)
        proper = lambda g: 1 < g < n
        setup = any(t["generation_gcds"] or proper(t.get("discriminant_gcd", 1)) for t in trials)
        first_two = any(j < 2 for t in trials for j, g in t.get("hits", []))
        any_hit = any(t.get("hits") for t in trials)
        counts["setup_split_inputs"] += int(setup)
        counts["first_two_split_inputs"] += int(first_two)
        counts["all_64_split_inputs"] += int(any_hit)
        counts["added_vs_first_two_and_setup"] += int(any_hit and not first_two and not setup)
        counts["nonsingular_seeds"] += sum("hits" in t for t in trials)
        counts["center_tests"] += sum(t.get("centers_tested", 0) for t in trials)
        records.append({"cohort": cohort, "label": label, "n": str(n), "trials": trials,
                        "cpu_seconds": round(process_time()-before, 5)})
    return {"source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "dependencies": {name:sha256((HERE/name).read_bytes()).hexdigest() for name in
                             ("torsor-coordinate-walk.py","torsor-coordinate-jump.py",
                              "torsor-centered-power.py","six-isogeny-neighbor-inputs.json")},
            "exponent": str(M), "width": WIDTH, "summary": summary, "records": records}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--test", action="store_true")
    cli.add_argument("--one", nargs=2, type=int, metavar=("N","SEED"))
    args = cli.parse_args()
    out = self_test() if args.test else solve(*args.one) if args.one else benchmark()
    print(json.dumps(out, indent=2))
