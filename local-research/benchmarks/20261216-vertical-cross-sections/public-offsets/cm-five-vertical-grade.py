"""Grade a sealed point-free comparison stream without opening a factor file."""
import json
from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path

from flint import fmpz

ROOT = Path(__file__).resolve().parent
PREFIX = "cm-five-vertical-"


def lucas(base, exponent, n):
    # Neighboring Dickson values V_k, V_{k+1} in R[w]/(w^2-5).
    def mul(left, right):
        a, b = left
        c, d = right
        return ((a*c+5*b*d) % n, (a*d+b*c) % n)

    def minus(a, b):
        return ((a[0]-b[0]) % n, (a[1]-b[1]) % n)

    two = (fmpz(2), fmpz(0))
    left, right = two, base
    for bit in bin(exponent)[2:]:
        middle = minus(mul(left, right), base)
        if bit == "0":
            left, right = minus(mul(left, left), two), middle
        else:
            left, right = middle, minus(mul(right, right), two)
    return tuple(map(int, left))


def verify_direct(row):
    n = int(row["n"])
    ring_mod = fmpz(n)
    exponent = lcm(*range(1, 257))
    checked = 0
    for key, tables in row["traces"].items():
        scale = int(key)
        for center_key, written in tables["smooth"].items():
            c = int(center_key)
            den = c**4-20*scale*c*c-80*scale**2
            inv = pow(den, -1, n)
            base = (fmpz((2*(c**4+80*scale**2)*inv) % n),
                    fmpz((24*scale*c*c*inv) % n))
            smooth = lucas(base, exponent, ring_mod)
            assert list(smooth) == written
            lifted = lucas(tuple(map(fmpz, smooth)), n**4-1, ring_mod)
            assert list(lifted) == tables["lifted"][center_key]
            checked += 2
    return checked


def main():
    stream = ROOT/(PREFIX+"rows.jsonl")
    digest = sha256(stream.read_bytes()).hexdigest()
    manifest = json.loads((ROOT/(PREFIX+"manifest.json")).read_text())
    for name, expected in manifest["sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == expected
    rows = [json.loads(line) for line in stream.read_text().splitlines()]
    assert [[r["family"],r["label"],r["n"]] for r in rows] == manifest["rows"]
    assert len(rows) == 137
    direct = {}
    families = defaultdict(Counter)
    distinct = set()
    for row in rows:
        n = int(row["n"])
        assert n not in distinct
        distinct.add(n)
        label = row["label"]
        if row["family"] in ("sanity","small") or label in ("row28","hard-0","matched-hard-0","A-1024"):
            direct[label] = verify_direct(row)
        signatures = defaultdict(set)
        def observe(stage, scale, args, value):
            g = gcd(n, value)
            if 1 < g < n:
                signatures[stage].add((scale,*args,g))
        for scale in (1,3):
            for c in range(1,9):
                observe("setup",scale,(c,),c**4-20*scale*c*c-80*scale**2)
            for name, table in row["traces"][str(scale)].items():
                for c_str,(a,b) in table.items():
                    c = int(c_str)
                    for target in (-2,2):
                        observe("one_trace",scale,(name,c,target),(a-target)**2-5*b*b)
                    for d_str,(u,v) in table.items():
                        d = int(d_str)
                        if c <= d:
                            observe("two_traces",scale,(name,c,d),(a-u)**2-5*(b+v)**2)
        scored = Counter()
        for hit in row["hits"]:
            stage, scale, factor = hit["stage"], hit["scale"], int(hit["factor"])
            assert 1 < factor < n and (n//factor)*factor == n
            if stage == "setup":
                args = (hit["center"],)
            elif stage == "one_trace":
                args = (hit["clock"],hit["center"],hit["target"])
            else:
                args = (hit["clock"],hit["first"],hit["second"])
            signatures[stage].remove((scale,*args,factor))
            scored[scale,stage] += 1
        assert not any(signatures.values())
        stats = families[row["family"]]
        stats["inputs"] += 1
        stats["any_split"] += bool(row["hits"])
        stats["cpu_seconds"] += row["cpu_seconds"]
        for scale in (1,3):
            stages = {stage for (t,stage) in scored if t == scale}
            stats[f"scale{scale}_any"] += bool(stages)
            stats[f"scale{scale}_setup_or_one_trace"] += bool(stages & {"setup","one_trace"})
            stats[f"scale{scale}_two_trace"] += "two_traces" in stages
            stats[f"scale{scale}_two_trace_only"] += stages == {"two_traces"}
        stats["scale1_only"] += any(t==1 for t,s in scored) and not any(t==3 for t,s in scored)
        stats["scale3_only"] += any(t==3 for t,s in scored) and not any(t==1 for t,s in scored)
    print(json.dumps({"stream_sha256":digest,"verified_rows":len(rows),
                      "direct_lucas_traces":sum(direct.values()),"direct_by_label":direct,
                      "cohorts":families}, indent=2))


if __name__ == "__main__":
    main()
