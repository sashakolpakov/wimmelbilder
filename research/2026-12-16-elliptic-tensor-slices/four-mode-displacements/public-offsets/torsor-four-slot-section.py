"""Blind rectangular search on four torsor quotient lines. Input JSONL is label, cohort, n."""
import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from math import gcd
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time

from flint import fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
BILINEAR = HERE / "torsor-tensor-bilinear.py"
WALK = HERE / "torsor-coordinate-walk.py"
DEPTH = 32
_WORKER = {}


def load_programs():
    _WORKER.update(run_path(str(BILINEAR)))
    _WORKER["torsor_program"] = run_path(str(WALK))["program"]


def form_products(left, right, n):
    return [(j, k, x*y % n) for j, x in left for k, y in right]


def section_search(n, banks, scales):
    left, right = (form_products(banks[i], banks[i+1], n) for i in (0, 2))
    if not left or not right:
        return {"tuples_per_scale": 0, "tests": {}}
    ring = fmpz_mod_poly_ctx(n)
    polynomial = _WORKER["root_product"](ring, [x for _, _, x in left])
    output = {}
    for name, scale in scales.items():
        values = [scale*x % n for _, _, x in right]
        residues = polynomial.multipoint_evaluate(values)
        aggregate = 1
        for value in residues:
            aggregate = aggregate * int(value) % n
        g = gcd(aggregate, n)
        # All banks contain units of square class +1 over both fields.
        # Thus one Jacobi-negative scale cannot support zeros at both primes.
        if g == n:
            raise ArithmeticError("both primes hit on a purportedly one-sided regular section")
        witness = None
        if g > 1:
            index = next(i for i, value in enumerate(residues) if int(value) % g == 0)
            j, k, _ = next(row for row in left if (row[2]-values[index]) % g == 0)
            l, m, _ = right[index]
            depths = (j,k,l,m)
            u = [dict(bank)[address] for bank,address in zip(banks, depths, strict=True)]
            difference = (u[0]*u[1]-scale*u[2]*u[3]) % n
            if gcd(difference, n) != g:
                raise ArithmeticError("failed to reproduce a four-slot divisor by direct substitution")
            restrictions = []
            for mask in range(15):
                v = [x if mask & (1 << pos) else 1 for pos,x in enumerate(u)]
                divisor = gcd(v[0]*v[1]-scale*v[2]*v[3], n)
                if 1 < divisor < n:
                    restrictions.append([mask, str(divisor)])
            witness = {"depths": depths, "difference": str(difference), "proper_restrictions": restrictions}
        output[name] = {"scale": str(scale), "product_gcd": str(g), "witness": witness}
    return {"tuples_per_scale":len(left)*len(right), "tests":output}


def evaluate(row):
    n = int(row["n"])
    start = process_time()
    native, scalar, trajectory_factors = [], [], set()
    for seed in range(4):
        b, full_xs, record = _WORKER["trajectory"](n, seed)
        potential = list(record["setup"])
        potential.extend(int(g) for _, j, g in record["chart_events"] if j is None or j < DEPTH)
        trajectory_factors.update(g for g in potential if 1 < g < n and n % g == 0)
        xs = full_xs[:DEPTH]
        model, _ = _WORKER["square_table"](n, seed, b, xs)
        inverse = pow(b, -1, n)
        def unit_table(values):
            out = []
            for j,x in enumerate(values):
                if x is not None:
                    if gcd(x,n) != 1:
                        raise ArithmeticError("nonunit in a regular bank")
                    out.append((j, int(x)*inverse % n))
            return out
        native.append(unit_table(xs))
        scalar.append(unit_table(model))
        if [j for j,_ in native[-1]] != [j for j,_ in scalar[-1]]:
            raise ArithmeticError("unmatched live addresses")
    independent, _ = _WORKER["retry_unit"](n, "lambda", 0, 0, character=-1)
    linked = _WORKER["torsor_program"](n, 0)[1]
    scales = {"independent":int(independent), "first_torsor_d":int(linked)}
    return {**row, "trajectory_factors":sorted(map(str,trajectory_factors)), "live_depths":[len(bank) for bank in native],
            "torsor":section_search(n, native, scales),
            "square":section_search(n, scalar, scales), "cpu_seconds":process_time()-start}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    rows = [json.loads(line) for line in args.inputs.read_text().splitlines()]
    assert all(set(row)=={"cohort","label","n"} for row in rows)
    assert len({int(row["n"]) for row in rows}) == len(rows)
    files = [Path(__file__), BILINEAR, WALK, args.inputs,
             HERE/"torsor-coordinate-jump.py", HERE/"torsor-affine-center-menu.py"]
    def emit(obj):
        print(json.dumps(obj, separators=(",", ":")), flush=True)
    emit({"kind":"manifest", "depths":DEPTH, "seeds":[0,1,2,3],
          "sha256":{file.name:hashlib.sha256(file.read_bytes()).hexdigest() for file in files}})
    start = monotonic()
    with ProcessPoolExecutor(max_workers=args.workers, initializer=load_programs) as pool:
        for row in pool.map(evaluate, rows):
            emit({"kind":"input", **row})
    emit({"kind":"complete", "rows":len(rows), "elapsed_seconds":monotonic()-start})


if __name__ == "__main__":
    main()
