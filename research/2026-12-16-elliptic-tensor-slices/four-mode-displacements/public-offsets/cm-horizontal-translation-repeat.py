"""Prospective common-translation comparison using decimal inputs and compiled sections."""
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
from runpy import run_path
from time import perf_counter
import json
import signal

from flint import fmpz, fmpz_mod_poly_ctx
from cm_horizontal_registered_traces import NonunitGuard

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "cm-horizontal-eight-curve-window.py"))
SEED = "cm-eight-curve-shift-repeat-v1"
COUNTS = {"fresh-24-00": 64, "matched-hard-0": 2, "hard-0": 2}
WIDTH = 8193


def choose_shift(n, trial):
    bits = n.bit_length()
    length = (bits + 7) // 8
    for attempt in range(1 << 32):
        prefix = f"{SEED}|{n}|{trial}|{attempt}|"
        stream = b"".join(sha256((prefix + str(block)).encode("ascii")).digest()
                          for block in range((length + 31) // 32))
        candidate = int.from_bytes(stream[:length], "big") & ((1 << bits) - 1)
        if candidate < n:
            return candidate, attempt
    raise RuntimeError("SHA rejection exhaustion")


def programs(n):
    ring = fmpz_mod_poly_ctx(n)
    D, coords = SOURCE["source"](n, ring)
    char = SOURCE["build_characteristic"](n, ring, coords["H"])
    sections = {}
    for view, vertex in [("original", "x"), ("doubled", "doubled_x")]:
        traces = coords[view]
        sums = []
        for subset in combinations(range(8), 4):
            value = sum((traces[i] for i in subset), ring(0))
            sums.append(([i + 1 for i in subset], char(value)))
        groups = {"base_unary": [("base", char(coords[vertex]))],
                  "trace_unary": [(i + 1, char(v)) for i, v in enumerate(traces)],
                  "eight_curve": sums}
        for name, terms in groups.items():
            poly = SOURCE["product_tree"]((p for _, p in terms), ring)
            sections[f"{view}.{name}"] = (poly, terms)
    return D, sections, SOURCE["fast_window"](n, ring)


def scan(n, center, total, terms, evaluate):
    first = center - WIDTH // 2
    values = evaluate(total, first)
    hits = []
    whole = proper = constituent_whole = 0
    divisors = set()
    for left in range(0, WIDTH, 64):
        if gcd(n, int(prod(map(fmpz, values[left:left+64])) % n)) == 1:
            continue
        for pos in range(left, min(left+64, WIDTH)):
            found = gcd(n, values[pos])
            if found == 1:
                continue
            t = first + pos
            assert int(total(t)) == values[pos]
            matches = []
            proper += found < n
            whole += found == n
            if found < n:
                divisors.add(found)
            for label, poly in terms:
                d = gcd(n, int(poly(t)))
                if d > 1:
                    matches.append([label, str(d)])
                if 1 < d < n:
                    divisors.add(d)
            assert matches
            constituent_whole += any(int(d) == n for _, d in matches)
            hits.append({"j": pos-WIDTH//2, "t": str(t), "gcd": str(found), "constituents": matches})
    for d in divisors:
        assert 1 < d < n and d * (n//d) == n
    return {"proper": proper, "whole": whole, "common_whole": constituent_whole,
            "divisors": list(map(str, sorted(divisors))), "hits": hits}


def interrupt(_signum, _frame):
    raise TimeoutError("120-second cap")


def main():
    proto = HERE / "cm-horizontal-translation-repeat-protocol.md"
    inputfile = HERE / "torsor-four-slot-inputs.jsonl"
    def digest(path):
        return sha256(path.read_bytes()).hexdigest()
    assert digest(proto) == "22b90b1e63bb99d2abc9c44b6656f8c50b6875de4e7d9ad0b902a2b82cdc1196"
    assert digest(inputfile) == "4285324209b37f7f4ae0c9c2f34a598ba5b080856a8255f087601142069bf873"
    inputs = [json.loads(line) for line in inputfile.read_text().splitlines()]
    moduli = {row["label"]: int(row["n"]) for row in inputs if row.get("label") in COUNTS}
    assert moduli.keys() == COUNTS.keys()
    shifts = {label: [choose_shift(moduli[label], i) for i in range(count)] for label, count in COUNTS.items()}
    sources = [Path(__file__), HERE/"cm-horizontal-eight-curve-window.py",
               HERE/"cm_horizontal_registered_traces.py", HERE/"cm-horizontal-orbit-section.py"]
    data = {"sources": {f.name: digest(f) for f in sources}, "protocol_sha256": digest(proto),
            "decimal_manifest_sha256": digest(inputfile), "seed": SEED, "width": WIDTH, "rows": {}}
    offset_bytes = json.dumps(shifts, sort_keys=True, separators=(",", ":")).encode("ascii")
    data["offsets_sha256"] = sha256(offset_bytes).hexdigest()
    print("Offsets frozen", data["offsets_sha256"], flush=True)
    signal.signal(signal.SIGALRM, interrupt)
    for label in COUNTS:
        n = moduli[label]
        tick = perf_counter()
        out = {"n": str(n), "requested": COUNTS[label], "trials": [], "status": "complete"}
        if label != "fresh-24-00":
            signal.setitimer(signal.ITIMER_REAL, 120)
        try:
            D, sections, evaluate = programs(n)
            out["D"] = D
            for trial, (offset, attempt) in enumerate(shifts[label]):
                record = {"trial": trial, "offset": str(offset), "attempt": attempt, "policies": {}}
                for name, (total, terms) in sections.items():
                    record["policies"][name] = [scan(n, offset+c, total, terms, evaluate) for c in (0, isqrt(n))]
                out["trials"].append(record)
        except TimeoutError:
            out["status"] = "time limit"
        except NonunitGuard as exc:
            g = exc.divisor
            assert n % g == 0
            out["status"] = "setup gcd"
            out["setup"] = [exc.name, str(g)]
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
        out["seconds"] = round(perf_counter()-tick, 3)
        counts = {}
        for trial in out["trials"]:
            for name, windows in trial["policies"].items():
                counts[name] = counts.get(name, 0) + int(any(w["divisors"] for w in windows))
        out["policy_splits"] = counts
        data["rows"][label] = out
        print(label, len(out["trials"]), out["seconds"], counts, flush=True)
        dst = HERE / "cm-horizontal-translation-repeat.json"
        tmp = dst.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(data, separators=(",", ":"))+"\n"); tmp.replace(dst)


if __name__ == "__main__":
    main()
