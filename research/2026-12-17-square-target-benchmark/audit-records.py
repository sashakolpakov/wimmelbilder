"""Audit saved reports and one fixed algebraic counterexample; run no sampler."""

import ast
from datetime import datetime, timezone
from decimal import Decimal
from fractions import Fraction
import hashlib
import json
from math import gcd, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dotted_call(node, name):
    return isinstance(node, ast.Call) and ast.unparse(node.func) == name


def main():
    result_path = HERE / "results.json"
    original = result_path.read_bytes()
    record = json.loads(original)
    rows = record["results"]
    require(record["fields"] == len(rows) == 20, "field count differs")
    require(record["degree"] == 3 and record["bit_length"] == 330,
            "record metadata differs")
    require([r["seed"] for r in rows] == list(range(20)), "seed order differs")
    keys = set(rows[0])
    for row in rows:
        require(set(row) == keys and row["status"] == "ok", "record shape differs")
        require(type(row["attempts"]) is int and row["attempts"] > 0,
                "invalid attempt count")
        require(len(row["points"]) == 2 and all(
            len(p) == 2 and all(type(x) is int for x in p)
            for p in row["points"]), "invalid saved point pair")
        require(row["cert"] == [True, True], "certificate flags differ")
        require(row["idx_ok"] is True and row["p_idx_ok"] is True,
                "index flags differ")
        require(row["coprime"] == [True] * 4, "coprimality flags differ")
        require(len(row["sat_indices"]) == 4, "index record length differs")
        require(Decimal(str(row["time"])) >= 0, "negative recorded time")

    # Parse the existing source, never import it or execute its functions.
    source = (HERE / "bench_sampler.py").read_text()
    module = ast.parse(source)
    for name, expression in [("h1", "delta * z1"), ("h2", "delta * z2")]:
        require(any(isinstance(n, ast.Assign)
                    and any(isinstance(t, ast.Name) and t.id == name for t in n.targets)
                    and ast.unparse(n.value) == expression for n in ast.walk(module)),
                "cofactor recovery expression differs")
    run = next(n for n in module.body
               if isinstance(n, ast.FunctionDef) and n.name == "run_field")
    setup_line = next(n.lineno for n in ast.walk(run)
                      if dotted_call(n, "setup"))
    timer = next(n for n in run.body if isinstance(n, ast.Assign)
                 and any(isinstance(t, ast.Name) and t.id == "t0"
                         for t in n.targets))
    attempt_line = next(n.lineno for n in ast.walk(run)
                       if dotted_call(n, "attempt"))
    require(dotted_call(timer.value, "time.time"), "timer clock differs")
    require(setup_line < timer.lineno < attempt_line, "timer placement differs")
    elapsed_values = [kw.value for n in ast.walk(run)
                      if isinstance(n, ast.Call) for kw in n.keywords
                      if kw.arg == "time"]
    elapsed_values += [n.value for n in ast.walk(run)
                       if isinstance(n, ast.Assign) and any(
                           isinstance(t, ast.Subscript)
                           and isinstance(t.slice, ast.Constant)
                           and t.slice.value == "time" for t in n.targets)]
    require(elapsed_values and all(
        isinstance(n, ast.BinOp) and isinstance(n.op, ast.Sub)
        and dotted_call(n.left, "time.time")
        and isinstance(n.right, ast.Name) and n.right.id == "t0"
        for n in elapsed_values), "elapsed-time expression differs")
    ast.parse((HERE / "square_target_core.py").read_text())

    # A fixed elementary counterexample; no modulus or search is involved.
    def form(x, y):
        return x ** 3 - 2 * y ** 3

    x, y, z, ell = 4, 2, 4, 3
    common = gcd(x, y)
    u, v = x // common, y // common
    quotient = Fraction(form(u, v), ell)
    is_square = (quotient >= 0
                 and isqrt(quotient.numerator) ** 2 == quotient.numerator
                 and isqrt(quotient.denominator) ** 2 == quotient.denominator)
    require(form(x, y) == ell * z ** 2, "counterexample equation failed")
    require(common == 2 and (u, v) == (2, 1) and not is_square,
            "counterexample normalization failed")
    require(form(u, v) == ell * common * Fraction(z, common ** 2) ** 2,
            "correct cubic normalization failed")
    require(all(t ** 3 - 2 != 0 for t in (-2, -1, 1, 2)),
            "rational-root irreducibility check failed")

    times = [Decimal(str(r["time"])) for r in rows]
    bound_files = [HERE / "results.json", HERE / "bench_sampler.py",
                   HERE / "square_target_core.py", HERE / "README.md", Path(__file__),
                   ROOT / "notes/quarter-sixth-path-audit.md"]
    report = {
        "schema": "square-target-saved-record-audit-v1",
        "checked_utc": datetime.now(timezone.utc).isoformat(),
        "state": "verified_record_accounting_only",
        "display_input": "ARSE-100",
        "artifact_sha256": {str(p.relative_to(ROOT)): digest(p) for p in bound_files},
        "fields_reported_ok": len(rows),
        "attempts_reported": sum(r["attempts"] for r in rows),
        "point_records": sum(len(r["points"]) for r in rows),
        "certificate_flags_reported_true": sum(len(r["cert"]) for r in rows),
        "mean_attempts": str(Decimal(sum(r["attempts"] for r in rows)) / len(rows)),
        "maximum_attempts": max(r["attempts"] for r in rows),
        "recorded_loop_seconds": {
            "minimum": str(min(times)), "maximum": str(max(times)),
            "mean": str(sum(times) / len(times)), "sum": str(sum(times)),
            "source_clock": "time.time", "setup_excluded": True,
            "imports_and_final_serialization_excluded": True,
            "includes_attempt_loop_and_certificate_work": True,
            "clock_adjustments_not_measured": True,
        },
        "omitted_certificate_data": [k for k in
            ["F", "I1s", "I2s", "J1s", "J2s"] if k not in keys],
        "recoverable_cofactors": {
            "h1": "delta*z1", "h2": "delta*z2",
            "scope": "Source-defined values recoverable from retained fields; no certificate verification",
        },
        "independent_certificate_verification": "not_possible_from_compact_record_alone",
        "source_binding_scope": "Current bytes at audit time; no pre-run source commitment supplied",
        "cubic_counterexample": {
            "form": "X^3-2Y^3", "ell": ell, "point": [x, y, z],
            "common_coordinate_factor": common, "primitive_pair": [u, v],
            "raw_value": form(x, y), "primitive_value": form(u, v),
            "primitive_value_over_ell": str(quotient),
            "primitive_value_over_ell_is_rational_square": is_square,
            "correct_normalization_verified": True,
            "irreducibility_check": "Monic cubic rational-root candidates ±1, ±2 all fail",
        },
        "scope": "JSON accounting, source AST inspection and fixed small polynomial identities only",
        "sampler_executed": False,
        "new_benchmark_draws": 0,
        "factor_search_performed": False,
        "probability_claim": None,
    }
    require(result_path.read_bytes() == original, "saved results changed during audit")
    out = HERE / "audit-records.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"state": report["state"], "fields": len(rows),
                      "attempts": report["attempts_reported"],
                      "certificate_flags": report["certificate_flags_reported_true"],
                      "counterexample_verified": True, "output": str(out)}))


if __name__ == "__main__":
    main()
