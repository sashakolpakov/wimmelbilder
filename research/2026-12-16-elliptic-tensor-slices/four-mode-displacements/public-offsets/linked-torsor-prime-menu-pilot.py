"""Frozen paired comparison on 28 generated inputs, using the archived torsor origin."""
import hashlib
import json
import math
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from runpy import run_path

import flint
from flint import fmpz, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
SRC = HERE / "linked-torsor-ten-hour" / "src"
STEM = Path(__file__).stem
FREEZE = HERE / (STEM + "-freeze.json")
RESULTS = HERE / (STEM + ".json")
PANEL = HERE / "ordinary-critical-cross-slice-freeze.json"
PREFIX = "matched-torsor-right-prime-20261217-paired-v1-"
ODD = tuple(range(1, 256, 2))
PRIMES = (1,) + tuple(x for x in range(257, 2048, 2)
                     if all(x % d for d in range(3, math.isqrt(x) + 1, 2)))[:127]
MENUS = {"odd": ODD, "prime": PRIMES}
E = 2**16 * math.lcm(*ODD)


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def timed(fn, *args):
    wall, cpu = time.perf_counter(), time.process_time()
    value = fn(*args)
    return value, {"wall_s": time.perf_counter()-wall, "cpu_s": time.process_time()-cpu}


def manifest():
    panel = json.loads(PANEL.read_bytes())["rows"]
    assert [r[:2] for r in panel] == [["matched", f"matched-hard-{i}"] for i in range(28)]
    fractions = {}
    for name, right in MENUS.items():
        assert len(right) == len(set(right)) == 128
        fractions[name] = 2*len({(i//math.gcd(i,j), j//math.gcd(i,j)) for i in ODD for j in right})
    assert fractions == {"odd": 26462, "prime": 32768}
    return dict(source_sha256=digest(Path(__file__)), panel_sha256=digest(PANEL),
                pinned_sources={p.name: digest(p) for p in sorted(SRC.glob("*.py"))},
                labels=[r[1] for r in panel], clock=str(E), B1=255, width=128,
                seed_prefix=PREFIX, one_seed_per_input="prefix + decimal index",
                left_multipliers=ODD, right_multipliers=MENUS, signed_reduced_fractions=fractions,
                strategy_order="odd first on even indices, prime first on odd indices",
                setup="Share the original chart, both contracted marks and left table. Build each right table with its own empty division-polynomial cache. Build a fresh left-root product for each scan.",
                section="regular x([i*e]P) - x([j*e]Q)/lambda modulo n, with the original Jacobi(lambda)=-1",
                detection="Multiply all 128 row evaluations. For any nonunit aggregate, inspect every nonunit row and every individual cell in it, including after an individual whole-modulus equality. Save all nonunit cells and every proper coordinate or origin guard. Exact divide every proper gcd.",
                fallback="Nonregular points omitted from the live rectangle and their original guard values logged. A missing chart is logged and its seed is never replaced.",
                threads=1)


def proper(n, value, **detail):
    if not 1 < value < n:
        return None
    q, rem = divmod(n, value)
    assert rem == 0 and q*value == n
    return dict(**detail, factor=str(value), cofactor=str(q), exact_division=True)


def lane_builder(lib, n, a, c, point):
    return lib["J"]["multiplier"](fmpz(n), fmpz(a), fmpz(c), *map(fmpz, point))[0]


def contract(lib, n, a, c, P):
    projected = lane_builder(lib, n, a, c, P)(E)
    guards = []
    point = lib["regular"](n, [projected], "initial", guards)[0]
    return point, guards


def table(lib, n, a, c, P, scalars):
    if P is None:
        return [None]*len(scalars), []
    at = lane_builder(lib, n, a, c, P)
    guards = []
    points = lib["regular"](n, [at(j) for j in scalars], "table", guards)
    return [None if p is None else p[0] for p in points], guards


def scan(lib, n, left, right, inverse, scalars):
    roots = [(j, x) for j, x in zip(ODD, left, strict=True) if x is not None]
    args = [(j, x*inverse % n) for j, x in zip(scalars, right, strict=True) if x is not None]
    marked, hits = [], []
    aggregate = 1
    if roots and args:
        poly = lib["BASE"]["root_product"](fmpz_mod_poly_ctx(n), [x for _, x in roots])
        values = [int(x) for x in poly.multipoint_evaluate([v for _, v in args])]
        for v in values:
            aggregate = aggregate*v % n
        if math.gcd(aggregate, n) > 1:
            for v, (j, y) in zip(values, args, strict=True):
                row_gcd = math.gcd(v, n)
                if row_gcd == 1:
                    continue
                cells = []
                for i, x in roots:
                    g = math.gcd(x-y, n)
                    if g > 1:
                        cells.append([i, str(g)])
                        hit = proper(n, g, left=i, right=j, kind="section",
                                     delta_mod_n=str((x-y) % n))
                        if hit:
                            hits.append(hit)
                assert cells
                marked.append(dict(right=j, row_gcd=str(row_gcd), nonunit_cells=cells))
    return dict(raw_cells=len(left)*len(right), live_cells=len(roots)*len(args),
                product_residue=str(aggregate), product_gcd=str(math.gcd(aggregate, n)),
                nonunit_rows=marked, first_witness=next(iter(hits), None), hits=hits)


def run_one(lib, i, n):
    seed = PREFIX + str(i)
    (setup, chart), origin_time = timed(lib["SELF"]["origins"], n, seed)
    base = dict(index=i, n=str(n), bits=n.bit_length(), seed=seed, origin=origin_time,
                setup_gcds=list(map(str,setup)), common_hits=[], menus={})
    for v in setup:
        hit = proper(n, int(v), kind="origin")
        if hit:
            base["common_hits"].append(hit)
    if chart is None:
        base["missing_chart"] = True
        return base
    a, c, P, lam, Q, _ = chart
    assert fmpz(lam).jacobi(n) == -1
    inv = pow(lam, -1, n)
    base.update(chart_hash=hashlib.sha256(f"{a}|{c}|{P}|{lam}|{Q}".encode()).hexdigest(),
                lambda_unit=str(lam))
    a2, c2 = lam*a % n, lam*lam*c % n
    (L, gl), base["left_contraction"] = timed(contract, lib, n, a, c, P)
    (R, gr), base["right_contraction"] = timed(contract, lib, n, a2, c2, Q)
    (left, left_guards), base["left_table"] = timed(table, lib, n, a, c, L, ODD)
    base["common_guards"] = {"left_contraction": gl, "right_contraction": gr, "left_table": left_guards}
    for stage, guards in base["common_guards"].items():
        for tag, k, kind, v in guards:
            hit = proper(n, int(v), kind="guard", stage=stage, coordinate=kind,
                         multiplier=ODD[k] if tag == "table" else 1)
            if hit:
                base["common_hits"].append(hit)
    for name in (("prime", "odd") if i%2 else ("odd", "prime")):
        scalars = MENUS[name]
        (right, guards), prep = timed(table, lib, n, a2, c2, R, scalars)
        stats, scan_time = timed(scan, lib, n, left, right, inv, scalars)
        guard_hits = []
        for _, k, kind, v in guards:
            hit = proper(n, int(v), kind="guard", stage="right_table", coordinate=kind,
                         multiplier=scalars[k])
            if hit:
                guard_hits.append(hit)
        base["menus"][name] = dict(right_table=prep, guards=guards, guard_hits=guard_hits,
                                   scan=scan_time, **stats)
    return base


def summarize(rows):
    summary = {}
    for name in MENUS:
        subset = [r for r in rows if name in r["menus"]]
        stages = {key: {unit: sum(r[key][unit] for r in subset) for unit in ("wall_s","cpu_s")}
                  for key in ("origin", "left_contraction", "right_contraction", "left_table")}
        for key in ("right_table","scan"):
            stages[key] = {unit: sum(r["menus"][name][key][unit] for r in subset)
                           for unit in ("wall_s","cpu_s")}
        summary[name] = dict(stages=stages, standalone={unit: sum(t[unit] for t in stages.values())
                                                       for unit in ("wall_s","cpu_s")},
                             raw_cells=sum(r["menus"][name]["raw_cells"] for r in subset),
                             live_cells=sum(r["menus"][name]["live_cells"] for r in subset),
                             split_indices=[r["index"] for r in rows if r["common_hits"] or
                                            (name in r["menus"] and (r["menus"][name]["hits"] or
                                                                     r["menus"][name]["guard_hits"]))])
    return summary


if __name__ == "__main__":
    if sys.argv[1:] == ["freeze"]:
        with FREEZE.open("x") as f:
            json.dump(dict(frozen_utc=now(), protocol=manifest()), f, indent=2)
    elif sys.argv[1:] == ["run"]:
        frozen = json.loads(FREEZE.read_bytes())
        assert frozen["protocol"] == json.loads(json.dumps(manifest()))
        assert not RESULTS.exists()
        rows = json.loads(PANEL.read_bytes())["rows"]
        flint.ctx.threads = 1
        assert flint.ctx.threads == 1
        data = []
        start_utc, wall, cpu = now(), time.perf_counter(), time.process_time()
        lib = run_path(str(SRC / "torsor-even-linked.py"))
        for i, (_, _, decimal) in enumerate(rows):
            data.append(run_one(lib, i, int(decimal)))
            print(f"completed {i+1}/{len(rows)}", file=sys.stderr, flush=True)
        result = dict(started_utc=start_utc, sealed_utc=now(), freeze_sha256=digest(FREEZE),
                      wall_s=time.perf_counter()-wall, cpu_s=time.process_time()-cpu,
                      python=sys.version, flint_version=flint.__FLINT_VERSION__,
                      loadavg_end=os.getloadavg(), summary=summarize(data), rows=data)
        with RESULTS.open("x") as f:
            json.dump(result, f, indent=2)
    else:
        sys.exit("use 'freeze' then 'run'")
