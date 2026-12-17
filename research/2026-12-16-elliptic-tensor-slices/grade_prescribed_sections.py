"""Collect the literal proper factors reported by the prescribed bielliptic section searches."""
from grade_moving_sections import sources, validate


def make_prescribed_table(group, inputs):
    tag = "matched" if group == "balanced" else group
    moduli = {n for _, n in inputs}
    def load(stem):
        return sources("bielliptic-" + stem + "-" + tag + ".jsonl", moduli)
    prescribed = load("prescribed-row")
    cross = load("eigen-cross")
    opposite = load("conjugate-opposite")
    multiple = load("conjugate-multisection")
    enlarged = load("prescribed-bsgs")
    cpu_matched = load("prescribed-cpu")
    output = {}
    for label, n in inputs:
        row = {}
        first = prescribed[n]
        assert first["name"] == label
        row["prescribed_setup"] = validate(n, [first["setup"].get("factor", 1)])
        for lane in ("natural", "B", "scalar_0", "scalar_1"):
            row["prescribed_" + lane] = validate(n, [e["factor"] for e in first[lane]["hits"]])
        eigen = cross[n]
        assert eigen["name"] == label and eigen["setup"] == first["setup"]
        for start, tape in eigen["runs"].items():
            guards = []
            for lane in tape["lanes"]:
                guards.extend(g for _, g in lane["ordinate_guards"])
                if lane["guard"]:
                    guards.append(lane["guard"][-1])
            row["eigen_cross_" + start + "_guards"] = validate(n, guards)
            for test in ("registered", "unscaled"):
                witness = tape[test]["witness"]
                row["eigen_cross_" + start + "_" + test] = validate(n, [witness["divisor"]] if witness else [])
        opp = opposite[n]
        assert opp["name"] == label
        guard = opp["guard"]
        row["opposite_parity_guards"] = validate(n, [guard["factor"]] if guard and guard["factor"] else [])
        for test in ("literal", "doubled"):
            witness = opp[test]["hit"]
            row["opposite_parity_" + test] = validate(n, [witness["factor"]] if witness else [])
        combined = multiple[n]
        assert combined["name"] == label and combined.get("setup") is None
        guards = []
        if combined["certificate_guard"]:
            guards.append(combined["certificate_guard"]["gcd"])
        guard = combined["target_ladder_guard"]
        if guard and guard["factor"]:
            guards.append(guard["factor"])
        for g in combined["curve_guards"]:
            guards.append(g["setup_factor"] if "setup_factor" in g else g["guard"][-1])
        row["conjugate_multisection_guards"] = validate(n, guards)
        for lane in ("two","four","scalar"):
            witness = combined[lane]["hit"]
            row["conjugate_multisection_" + lane] = validate(n, [witness["factor"]] if witness else [])
        met = enlarged[n]
        assert met["name"] == label
        for lane in ("natural","B"):
            arm = met[lane]
            vals = [g for _,g in arm["hits"]]
            row["prescribed_bsgs_" + lane] = validate(n, vals)
            row["prescribed_bsgs_" + lane + "_guards"] = validate(
                n, [arm["guard"]["divisor"]] if arm["guard"] else [])
        for idx,arm in enumerate(met["scalars"]):
            row["prescribed_bsgs_scalar_" + str(idx)] = validate(n, [g for _,g in arm["hits"]])
        cpu = cpu_matched[n]
        assert cpu["name"] == label
        row["prescribed_bsgs_cpu_matched_scalar"] = validate(
            n, [g for _, hits in cpu["hits"] for _, g in hits])
        output[n] = row
    return output
