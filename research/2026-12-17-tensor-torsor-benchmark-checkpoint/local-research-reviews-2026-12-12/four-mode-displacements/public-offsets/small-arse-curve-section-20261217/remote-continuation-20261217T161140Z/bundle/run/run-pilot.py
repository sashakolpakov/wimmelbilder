"""Bounded paired section experiment on five committed synthetic fixtures."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import sys
from time import monotonic, process_time


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
PUBLIC_HASH = "86bcdd0f74f37241e988e3c41d470edd02fbab2bde1a2ad51c44e8c667ca94cf"
NAMES = ("generated-arse-16-01", "generated-arse-16-02", "generated-arse-50-01",
         "generated-arse-50-02", "generated-arse-100-01")
A_VALUES = (1, 2, 3, 5)
SEEDS = tuple(range(4, 1028))
BOUNDS = (255, 2047, 8191)
RUN_NAMES = NAMES[2:]
WALL_BUDGET_SECONDS = 7200
PLANNED_CELLS = len(RUN_NAMES)*len(SEEDS)*len(A_VALUES)*len(BOUNDS)
METHODS = ("axis_u_zero", "axis_v_zero", "scalar_infinity", "return", "shift_2",
           "shift_3", "quadratic_0", "quadratic_1", "control_R", "control_R_square",
           "control_R_return_product", "control_Q0_square")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def save_new(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2)
        stream.write("\n")


def utc():
    return datetime.now(timezone.utc).isoformat()


def proper(n, divisor):
    return 1 < divisor < n


def witness(n, divisor, method, classification, row):
    cofactor, remainder = divmod(n, divisor)
    assert proper(n, divisor) and remainder == 0
    return {"method": method, "classification": classification,
            "divisor": str(divisor), "cofactor": str(cofactor),
            "input_sha256": row["input_sha256"], "name": row["name"],
            "seed": row["seed"], "a": row["a"], "bound": row["bound"]}


def curve_data(n, a, origin, jump):
    b, d, u0, v0, generation_gcds = origin
    t0 = u0*v0 % n
    c = (d-b*u0*u0-v0*v0+a*u0*u0*v0*v0)*pow(t0, -1, n) % n
    A, C = jump["jacobian_curve"](n, a, b, c, d)
    X, Y = jump["phi"]((u0, v0), a, b, c, n)
    assert ((1-a*u0*u0)*v0*v0+c*u0*v0+b*u0*u0-d) % n == 0
    assert (Y*Y-X*(X*X+A*X+C)) % n == 0
    guards = {"model_units": gcd(n, 2*a*b*d*u0*v0),
              "model_discriminant": gcd(n, A*A-4*C),
              "initial_X": gcd(n, X), "initial_Y": gcd(n, Y)}
    data = {"b": str(b), "d": str(d), "u0": str(u0), "v0": str(v0),
            "t0": str(t0), "c": str(c), "A": str(A), "C": str(C),
            "initial_X": str(X), "initial_Y": str(Y),
            "B_X": str(4*a*d % n), "B_Y": str(4*a*c*d % n),
            "integer_lift_D": str(d), "integer_lift_d": str(d-a*n*n+c*n),
            "generation_gcds": list(map(str, generation_gcds)),
            "setup_gcds": {key: str(value) for key, value in guards.items()}}
    return data, guards, (A, C, X, Y)


def grade_point(n, a, data, point):
    Xp, Yp, Zp = point
    A, C = int(data["A"]), int(data["C"])
    c, d, b, t0 = (int(data[key]) for key in ("c", "d", "b", "t0"))
    z2 = Zp*Zp % n
    z3 = z2*Zp % n
    equation = (Yp*Yp-Xp**3-A*Xp*Xp*z2-C*Xp*z2*z2) % n
    common = gcd(n, Xp, Yp, Zp)
    assert equation == 0, "projective curve equation failed"
    record = {"projective": list(map(str, point)), "projective_equation_residue": str(equation),
              "projective_common_gcd": str(common), "results": {}}
    if common != 1:
        record.update(state="projective_guard", uv_chart_valid=False)
        return record
    R = (Yp-c*Xp*Zp) % n
    H = 2*a*Zp*(4*b*z2-Xp) % n
    returned = (R-t0*H) % n
    q0 = (R*R-d*t0*t0*H*H) % n
    q1 = (returned*returned-d*t0*t0*H*H) % n
    raw = {"axis_u_zero": gcd(n, Xp, Yp),
           "axis_v_zero": gcd(n, Xp-int(data["B_X"])*z2, Yp-int(data["B_Y"])*z3),
           "scalar_infinity": gcd(n, Zp), "return": gcd(n, returned),
           "shift_2": gcd(n, R-2*t0*H), "shift_3": gcd(n, R-3*t0*H),
           "quadratic_0": gcd(n, q0), "quadratic_1": gcd(n, q1),
           "control_R": gcd(n, R), "control_R_square": gcd(n, R*R),
           "control_R_return_product": gcd(n, R*returned),
           "control_Q0_square": gcd(n, q0*q0)}
    assert raw["control_R"] == raw["control_R_square"]
    assert raw["quadratic_0"] == raw["control_Q0_square"]
    chart_gcd = gcd(n, H)
    intrinsic = {"axis_u_zero", "axis_v_zero", "scalar_infinity"}
    results = {name: {"gcd": str(raw[name]), "proper": proper(n, raw[name]),
                     "interpretation_valid": name in intrinsic or chart_gcd == 1}
               for name in METHODS}
    record.update(R=str(R), H=str(H), uv_chart_gcd=str(chart_gcd),
                  uv_chart_valid=chart_gcd == 1, results=results)
    return record


def main():
    if len(sys.argv) != 1:
        raise SystemExit("This runner takes no arguments and uses the committed five-input manifest.")
    outputs = ("pilot-freeze.json", "pilot-rows.jsonl", "pilot-summary.json", "pilot-calibration.json")
    if any((HERE/name).exists() for name in outputs):
        raise SystemExit("Existing pilot artifacts require preservation; refusing to overwrite.")
    public = HERE/"public-inputs.json"
    assert digest(public) == PUBLIC_HASH
    inputs = json.loads(public.read_bytes())["inputs"]
    assert tuple(row["name"] for row in inputs) == NAMES
    for item in inputs:
        assert sha256(item["n"].encode("ascii")).hexdigest() == item["n_sha256"]
        assert int(item["n"]) > 1 and int(item["n"]) % 2 == 1
    sources = [Path(__file__).resolve(), SOURCE/"torsor-coordinate-jump.py", SOURCE/"torsor-coordinate-walk.py"]
    hashes = {str(path.relative_to(SOURCE)): digest(path) for path in sources}
    jump = run_path(str(SOURCE/"torsor-coordinate-jump.py"))
    walk = jump["WALK"]
    assert hashes == {str(path.relative_to(SOURCE)): digest(path) for path in sources}
    clocks = {}
    for bound in BOUNDS:
        value = 1
        for odd in range(1, bound+1, 2):
            value = lcm(value, odd)
        clocks[bound] = value

    # Calibration uses the first public fixture and its deterministic origin.
    n = int(inputs[0]["n"])
    data, guards, args = curve_data(n, 1, walk["program"](n, 0), jump)
    assert all(value == 1 for value in guards.values())
    multiply, _ = jump["multiplier"](n, *args)
    first = grade_point(n, 1, data, multiply(1))
    assert first["projective"] == [str(args[2]), str(args[3]), "1"]
    assert first["results"]["return"]["gcd"] == str(n)
    third = grade_point(n, 1, data, multiply(3))
    expected = jump["field_scale"](3, (args[2], args[3]), args[0], args[1], n)
    px, py, pz = map(int, third["projective"])
    assert gcd(n, pz) == 1
    assert (px*pow(pz, -2, n) % n, py*pow(pz, -3, n) % n) == expected
    save_new(HERE/"pilot-calibration.json", {
        "name": inputs[0]["name"], "input_sha256": inputs[0]["n_sha256"],
        "seed": 0, "a": 1, "scalars": [1, 3], "checks_passed": True,
        "source_sha256": hashes})
    inputs = [item for item in inputs if item["name"] in RUN_NAMES]
    freeze = {"schema": "synthetic-paired-sections-v1", "created_utc": utc(),
              "public_manifest_sha256": PUBLIC_HASH, "source_sha256": hashes,
              "calibration_sha256": digest(HERE/"pilot-calibration.json"),
              "input_names": list(RUN_NAMES), "seeds": list(SEEDS), "a_values": list(A_VALUES),
              "bounds": list(BOUNDS), "methods": list(METHODS),
              "clocks": {str(k): {"decimal": str(v), "bits": v.bit_length(),
                         "sha256": sha256(str(v).encode()).hexdigest()} for k, v in clocks.items()},
              "planned_cells": PLANNED_CELLS, "wall_budget_seconds": WALL_BUDGET_SECONDS,
              "order": "seed, a, input manifest order; each curve completes all ascending bounds",
              "deadline_check": "between complete three-bound curve groups", "stop_on_hit": False,
              "shared_origin": "same b,d,u0,v0 for all a at each input and seed",
              "chart": "R/H interpreted only where H is a unit; raw gcds retain validity labels",
              "sampling_scope": "Observed paired outcomes; origin-dependent targets carry no assumed fixed-target sampling law",
              "integer_lifts": "D=d; d_lift=d-a*N^2+c*N; unknown integer factor-pair incidence is unasserted",
              "cost_scope": "Origin generation charged once, model/cache setup once per curve, multiplication and all sections per cell; summary records total process CPU"}
    save_new(HERE/"pilot-freeze.json", freeze)
    start_wall, start_cpu = monotonic(), process_time()
    started = utc()
    origins = {}
    counts = Counter()
    hits = defaultdict(set)
    charged = 0.0
    state, failure = "complete", None
    try:
        with (HERE/"pilot-rows.jsonl").open("x", buffering=1) as stream:
            for seed in SEEDS:
                for a in A_VALUES:
                    for item in inputs:
                        if monotonic()-start_wall >= WALL_BUDGET_SECONDS:
                            state = "wall_budget"
                            break
                        n = int(item["n"])
                        tick = process_time()
                        key = (item["name"], seed)
                        generation_charged = key not in origins
                        if generation_charged:
                            origins[key] = walk["program"](n, seed)
                        origin = origins[key]
                        data, guards, args = curve_data(n, a, origin, jump)
                        regular = all(value == 1 for value in guards.values())
                        if regular:
                            multiply, cache_size = jump["multiplier"](n, *args)
                        model_cpu = process_time()-tick
                        for position, bound in enumerate(BOUNDS):
                            cell_start = process_time()
                            row = {"name": item["name"], "input_sha256": item["n_sha256"],
                                   "seed": seed, "a": a, "bound": bound, "curve": data,
                                   "clock_sha256": freeze["clocks"][str(bound)]["sha256"],
                                   "state": "regular" if regular else "setup_guard",
                                   "origin_generation_charged": generation_charged and position == 0,
                                   "shared_geometry_cpu_s": model_cpu if position == 0 else 0.0,
                                   "multiply_cpu_s": 0.0, "sections_cpu_s": 0.0, "witnesses": []}
                            if position == 0:
                                for name, divisor in guards.items():
                                    if proper(n, divisor):
                                        row["witnesses"].append(witness(n, divisor, name, "setup_guard", row))
                                if generation_charged:
                                    for divisor in origin[4]:
                                        row["witnesses"].append(witness(n, divisor, "origin_generation", "setup_guard", row))
                            if regular:
                                tick = process_time()
                                point = multiply(clocks[bound])
                                row["multiply_cpu_s"] = process_time()-tick
                                tick = process_time()
                                row.update(grade_point(n, a, data, point))
                                common = int(row["projective_common_gcd"])
                                if proper(n, common):
                                    row["witnesses"].append(witness(n, common, "projective_common_gcd", "chart_guard", row))
                                chart = int(row.get("uv_chart_gcd", "1"))
                                if proper(n, chart):
                                    row["witnesses"].append(witness(n, chart, "uv_denominator", "chart_guard", row))
                                for name, result in row["results"].items():
                                    if result["proper"]:
                                        category = "section" if result["interpretation_valid"] else "raw_invalid_chart"
                                        if name == "scalar_infinity":
                                            category = "scalar_infinity"
                                        row["witnesses"].append(witness(n, int(result["gcd"]), name, category, row))
                                row["cache_entries"] = cache_size()
                                row["sections_cpu_s"] = process_time()-tick
                            row["cell_compute_cpu_s"] = process_time()-cell_start+row["shared_geometry_cpu_s"]
                            charged += row["cell_compute_cpu_s"]
                            counts[row["state"]] += 1
                            counts["completed_cells"] += 1
                            for found in row["witnesses"]:
                                hits[found["classification"]+"/"+found["method"]].add(item["name"])
                            stream.write(json.dumps(row, sort_keys=True)+"\n")
                            stream.flush()
                        print(json.dumps({"name": item["name"], "seed": seed, "a": a,
                              "completed_cells": counts["completed_cells"],
                              "wall_s": round(monotonic()-start_wall, 3)}), flush=True)
                    if state == "wall_budget":
                        break
                if state == "wall_budget":
                    break
    except Exception as error:
        state = "error"
        failure = {"type": type(error).__name__, "message": str(error)}
    unchanged = hashes == {str(path.relative_to(SOURCE)): digest(path) for path in sources}
    if not unchanged:
        state = "source_changed"
    summary = {"schema": freeze["schema"], "state": state, "started_utc": started,
               "finished_utc": utc(), "planned_cells": PLANNED_CELLS, "counts": dict(counts),
               "wall_seconds": monotonic()-start_wall, "total_process_cpu_s": process_time()-start_cpu,
               "sum_cell_compute_cpu_s": charged,
               "distinct_inputs_by_witness_class_and_method": {k: sorted(v) for k, v in sorted(hits.items())},
               "freeze_sha256": digest(HERE/"pilot-freeze.json"),
               "rows_sha256": digest(HERE/"pilot-rows.jsonl"),
               "source_hashes_unchanged": unchanged, "failure": failure, "independent_grade": "pending"}
    save_new(HERE/"pilot-summary.json", summary)
    print(json.dumps(summary, indent=2), flush=True)
    return 0 if state in ("complete", "wall_budget") else 1


if __name__ == "__main__":
    sys.exit(main())
