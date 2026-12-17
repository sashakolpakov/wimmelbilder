"""Rebuild the 84-input table directly from the independent solver receipts."""
import csv
import hashlib
from grade_moving_sections import make_table
from grade_formal_sections import make_formal_table
from grade_prescribed_sections import make_prescribed_table
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P = ROOT / "four-mode-displacements/public-offsets"
KNOWN = ROOT / "cubic-reproducibility-audit/known-rsa"


def read_rows(*stems):
    rows = {}
    for stem in stems:
        for line in (P / (stem + ".jsonl")).read_text().splitlines():
            row = json.loads(line)
            n = int(row["n"])
            assert n not in rows
            rows[n] = row
    return rows


def divisors(n, values):
    values = {int(v) for v in values} - {1, n}
    assert all(1 < g < n and n % g == 0 for g in values)
    return ",".join(map(str, sorted(values))) if values else "no split"


def coefficient_tensor(row):
    lower, full = [], []
    guard = row.get("guard")
    if guard:
        lower.append(guard[1])
    for axes, scores in row.get("values", {}).items():
        for events in scores.values():
            (full if len(axes) == 4 else lower).extend(g for _, g in events)
    return lower, full


def hessian(row):
    lower, full = [], []
    for layer in row["layers"].values():
        lower.extend(e[2] for lane in layer["guards"] for e in lane)
        lower.extend(w["divisor"] for w in layer["self_returns"] if w)
        lower.extend(w["divisor"] for w in layer["other_pairs"].values() if w)
        for key, w in layer["masks"].items():
            if w:
                (full if key == "15" else lower).append(w["divisor"])
    return lower, full


def conjugate_tensor(row):
    lower, full = [], []
    for result in row["rows"]:
        lower.append(result["guard"])
        for status, value in result.get("tests", []):
            if status in ("pivot", "content"):
                (full if result["subset"] == "012" else lower).append(value)
    return lower, full


def main():
    names = {int(r["p"]) * int(r["q"]): r["challenge"]
             for r in json.loads((KNOWN / "grading-key.json").read_text())}
    library = json.loads((P / "four-elliptic-flattening-product.json").read_text())["records"]
    output = []
    for group, src, cmtag, rationaltag, hessianfiles in [
            ("hard", P / "user-rsa-28-decimals.tsv", "hard", "hard", ["hard"]),
            ("known", KNOWN / "N.tsv", "known", "known", ["known"]),
            ("balanced", P / "elliptic-large-balanced.tsv", "balanced-holdout", "random", ["holdout0", "holdout1"])]:
        inputs = [(s.split()[0], int(s.split()[1])) for s in src.read_text().splitlines()]
        moving = make_table(group, inputs)
        prescribed = make_prescribed_table(group, inputs)
        formal = make_formal_table(group, inputs)
        ns = {n for _, n in inputs}
        def pencil_rows(stem):
            data = json.loads((P / (stem + "-" + group + ".json")).read_text())
            assert data["input_sha256"] == hashlib.sha256(src.read_bytes()).hexdigest()
            result = {int(v["n"]): v for v in data["rows"]}
            assert len(result) == len(data["rows"]) == 28 and result.keys() == ns
            return result
        pencil = pencil_rows("elliptic-four-pencil")
        resolvent = pencil_rows("elliptic-four-pencil-resolvent")
        cm = read_rows("elliptic-four-curve-" + cmtag)
        hess = read_rows(*["elliptic-hessian-four-" + f for f in hessianfiles])
        conj = read_rows("elliptic-thirty-" + group)
        rational = read_rows("elliptic-four-balanced-power-" + rationaltag)
        high_tag = "matched" if group == "balanced" else group
        high = read_rows("elliptic-higher-arity-" + high_tag + "-0")
        folded = read_rows("elliptic-hessian-folded-" + high_tag + "-0of1")
        selector = read_rows("elliptic-hessian-selector-" + high_tag + "-0of1")
        norm = read_rows("elliptic-twenty-normalized-" + high_tag + "-0of1")
        assert high.keys() == folded.keys() == selector.keys() == norm.keys() == ns
        restarts = read_rows("elliptic-higher-arity-restarts-hard-0") if group == "hard" else {}
        if restarts:
            assert restarts.keys() == ns
        local = library[group]
        assert local["source_sha256"] == hashlib.sha256(src.read_bytes()).hexdigest()
        flattened = {r["id"]: r["gcd"] for r in local["rows"]}
        assert set(flattened) == {label for label, _ in inputs}
        assert len(ns) == len(inputs) == 28 and cm.keys() == hess.keys() == conj.keys() == rational.keys() == ns
        for label, n in inputs:
            r = dict(cohort=group, id=label, known_name=names[n] if group == "known" else "", n=n)
            for prefix, (lower, full) in [
                    ("cm_cubic", coefficient_tensor(cm[n])), ("hessian", hessian(hess[n])),
                    ("degree30", conjugate_tensor(conj[n]))]:
                r[prefix + "_proper_subsets_and_guards"] = divisors(n, lower)
                r[prefix + "_full"] = divisors(n, full)
            r["integer_determinant_library"] = divisors(n, [flattened[label]])
            for i, data in enumerate(rational[n]["runs"]):
                assert int(data["B"]) == (1 if i == 0 else (1 << (2 * (n.bit_length() // 8))) + 1)
                prefix = ["rational_N", "rational_BN"][i]
                lower, full = coefficient_tensor(data)
                r[prefix + "_proper_subsets"] = divisors(n, lower)
                r[prefix + "_full"] = divisors(n, full)
                r[prefix + "_matched_scalar"] = divisors(n, [data["scalar_gcd"]])
            quartic = pencil[n]
            factors = [quartic["guard"]] + [w["factor"] for w in quartic["proper"]]
            r["moving_pencil_any_parameter"] = divisors(n, factors)
            for mode in ("tensor", "hash"):
                w = resolvent[n][mode]["proper"]
                r["resolvent_" + mode] = divisors(n, [w] if w else [])
            guards = lambda lane: [event[2] for entries in lane["guards"] for event in entries]
            def witness(record):
                return [record["witness"]["divisor"]] if record["witness"] else []
            for arity, scan in high[n]["scans"].items():
                r["arity_" + arity] = divisors(n, guards(scan) + witness(scan))
            f = folded[n]
            r["folded_any_orientation"] = divisors(
                n, guards(f) + [g for record in f["results"].values() for g in witness(record)])
            s = selector[n]
            r["jacobi_selected_orientation"] = divisors(
                n, guards(s) + s["guard_from_symbol"] + witness(s["sections"][s["selected"]]))
            if restarts:
                factors = [g for scan in restarts[n]["runs"].values() for g in guards(scan) + witness(scan)]
                r["five_four_curve_restarts"] = divisors(n, factors)
            else:
                r["five_four_curve_restarts"] = "not run"
            z = norm[n]
            zguards = [e[2] for lane in z["true_guards"] for e in lane]
            drawguards = [e[2] for lane in z["independent_draw_guards"] for e in lane]
            def section_values(item):
                factors = [item["section"]["divisor"]] if item.get("section") else []
                if item.get("extra_root"):
                    factors.extend(g for _, g in item["extra_root"]["gcds"])
                return factors
            r["normalized_20"] = divisors(n, zguards + section_values(z["normalized"]))
            for model in ("recurrence", "powers"):
                actual = "recurrence" if model == "powers" and z["powers_alias_recurrence"] else model
                native_guards = [e[2] for lane in z["model_guards"][actual] for e in lane]
                r["normalized_scalar_" + model] = divisors(
                    n, drawguards + native_guards + section_values(z["synthetic"][actual]))
            r.update(moving[n])
            r.update(prescribed[n])
            r.update(formal[n])
            output.append(r)
    with (ROOT / "larger-tensor-outcomes.tsv").open("w") as f:
        writer = csv.DictWriter(f, list(output[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    print(len(output), "verified decimal input rows")


if __name__ == "__main__":
    main()
