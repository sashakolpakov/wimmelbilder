"""Columns for the later moving-section and genus-two benchmark receipts."""
from pathlib import Path
import csv
import json

DATA = Path(__file__).resolve().parent / "four-mode-displacements/public-offsets"


def sources(pattern, expected):
    rows = {}
    for path in sorted(DATA.glob(pattern)):
        for line in path.read_text().splitlines():
            row = json.loads(line)
            n = int(row["n"])
            assert n not in rows
            rows[n] = row
    assert rows.keys() == expected
    return rows


def validate(n, factors):
    values = {int(x) for x in factors} - {1, n}
    assert all(1 < value < n and n % value == 0 for value in values)
    return ",".join(map(str, sorted(values))) if values else "no split"


def division_events(values, full):
    return [g for axes, tests in values.items() if (len(axes) == 4) == full
            for hits in tests.values() for _, g in hits]


def guards(values):
    return [g[-1] for g in values if g]


def make_table(group, inputs):
    tag = "matched" if group == "balanced" else group
    ns = {n for _, n in inputs}
    lags = sources("elliptic-moving-exponent-" + tag + ".jsonl", ns)
    centers = sources("elliptic-moving-section-" + tag + ".jsonl", ns)
    theta = sources("bielliptic-theta-" + tag + "-*.jsonl", ns)
    high = sources("bielliptic-moving-multipliers-" + tag + "-*.jsonl", ns)
    horizontal = sources("bielliptic-horizontal-" + tag + "-*.jsonl", ns)
    selector = sources("bielliptic-horizontal-selector-" + tag + "-*.jsonl", ns)
    with (DATA / "bielliptic-horizontal-discriminant-by-input.tsv").open() as f:
        disc_rows = [r for r in csv.DictReader(f, delimiter="\t") if r["group"] == tag]
    disc = {(int(r["n"]), r["arm"]): r for r in disc_rows}
    assert len(disc) == len(disc_rows) == 3 * len(ns)
    richelot = json.loads((DATA / ("genus-two-richelot-" + tag + ".json")).read_text())
    assert richelot["panel"] == tag and richelot["trials"] == 64
    assert set(richelot["inputs"]) == {label for label, _ in inputs}
    output = {}
    for label, n in inputs:
        result = {}
        for i, choice in enumerate(("minus", "plus")):
            run = lags[n]["runs"][i]
            result["moving_lag_" + choice + "_full"] = validate(n, division_events(run["values"], True))
            result["moving_lag_" + choice + "_lower_and_scalar"] = validate(
                n, division_events(run["values"], False) + [run["scalar_gcd"]])
        for name in ("sqrt", "hash"):
            run = centers[n][name]
            for full in (True, False):
                events = [g for s in run["settings"] for g in division_events(s["values"], full)]
                if not full:
                    events.extend(run["numerical_setup_gcds"])
                result["moving_center_" + name + ("_full" if full else "_lower_and_setup")] = validate(n, events)
        t = theta[n]
        for arm in ("coupled", "crossed"):
            events = guards([t.get("setup_guard"), t.get("first_guard")])
            if arm in t:
                scan = t[arm]
                events += guards([scan["second_guard"]])
                if scan["witness"]:
                    events.append(scan["witness"]["divisor"])
            result["genus_two_theta_" + arm] = validate(n, events)
        r = richelot["inputs"][label]
        assert int(r["bits"]) == n.bit_length()
        for stage in ("first", "second", "guards"):
            events = [w["divisor"] for w in r["hits"]
                      if (w["stage"] == stage or (stage == "guards" and "guard" in w["stage"]))]
            result["richelot_" + stage] = validate(n, events)
        h = high[n]
        for move in ("N", "N-isqrt", "N2-1"):
            visited = h.get("origins", {}).get(move)
            for direction in ("coupled", "crossed"):
                events = guards([h.get("setup_guard")])
                if visited:
                    events += guards([w["guard"] for w in visited["walks"]])
                    witness = visited[direction]["witness"]
                    if witness:
                        events.append(witness["divisor"])
                result["theta_multiplier_" + move + "_" + direction] = validate(n, events)
        for mode, raw in (("ordinate", horizontal[n]), ("selected_ordinate", selector[n])):
            base_guards = guards([raw.get("guard"), *raw.get("guards", raw.get("source_guards", []))])
            for direction in ("coupled", "crossed", "single"):
                events = base_guards[:]
                arm = raw.get(direction)
                if arm:
                    if mode == "selected_ordinate":
                        events += guards(arm["zero_gcds"])
                        scans = arm["classes"].values()
                    else:
                        scans = [arm]
                    events += [wit["gcd"] for s in scans for wit in s["witnesses"].values() if wit]
                result[mode + "_" + direction] = validate(n, events)
        for arm in ("coupled", "crossed", "single"):
            row = disc[n, arm]
            assert row["id"] == label
            assert not any(int(row[name]) for name in ("minus_proper", "plus_proper", "zero_proper", "hash_proper"))
            result["horizontal_discriminant_" + arm] = validate(n, row["zero_divisors"].split())
        output[n] = result
    return output
