"""Replay the prespecified unmarked six-prime rectangles and ordinary conic coordinates.

Requires Python 3, SymPy and PARI/GP. Run in any directory. Protocol and seeds are
read beside this file; the result is written to the output path on the command line.
"""
import argparse
import base64
from collections import Counter
import hashlib
import json
from math import gcd
from pathlib import Path
import random
import subprocess
import zlib

from sympy import isprime, jacobi_symbol


ROOT = Path(__file__).resolve().parent
NATIVE = (4087, 21353, 3127)
TRIALS = 500_000
OUTCOMES = (
    "outside_box", "composite_L0", "composite_L1", "composite_L2",
    "composite_H0", "composite_H1", "composite_H2", "different_bottom_colors",
    "solved_no_proper_gcd", "solved_proper_gcd", "solver_error",
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def ordinary_points(n, cells, kappa):
    l0, _, l2, h0, _, h2 = cells
    channels = [(h0, l0, kappa), (h2, l2, kappa), (l0*h2, l2*h0, -kappa)]
    commands = [f"v={cells};if(!prod(i=1,#v,isprime(v[i])),error(\"helper primality\"));addprimes(v);"]
    commands.extend(f"print(Vec(qfsolve(matdiagonal([{a},-{b},-{e}]))));"
                    if e > 0 else f"print(Vec(qfsolve(matdiagonal([{a},-{b},1]))));"
                    for a, b, e in channels)
    gp = subprocess.run(["gp", "-q", "-f"], input="\n".join(commands)+"\n",
                        text=True, capture_output=True, timeout=30, check=True)
    if gp.stderr.strip():
        raise ValueError(gp.stderr.strip())
    output = [json.loads(line) for line in gp.stdout.splitlines()]
    if len(output) != 3:
        raise ValueError("wrong number of PARI solutions")
    records = []
    for xyz, (a, b, e) in zip(output, channels):
        if not isinstance(xyz, list) or len(xyz) != 3:
            raise ValueError("missing conic point")
        content = gcd(*xyz)
        if content <= 0:
            raise ValueError("zero vector")
        coords = [z//content for z in xyz]
        if next(z for z in coords if z) < 0:
            coords = [-z for z in coords]
        x, y, z = coords
        assert gcd(*coords) == 1 and a*x*x-b*y*y == e*z*z
        records.append({"diagonal":[a,-b,-e], "point":coords,
                        "native_gcds":[gcd(n,z) for z in coords]})
    return records


def panel(n, seed):
    assert seed == digest(("six-prime-native-blind-v1|"+str(n)).encode("ascii"))
    rng = random.Random(int(seed, 16))
    top = 131072*n
    bottom = top//2
    first = bottom+1+(3-(bottom+1))%8
    count = 1+(top-first)//8
    codes = bytearray()
    records = []
    for trial in range(TRIALS):
        b = first+8*rng.randrange(count)
        s = rng.randint(1,12)
        v = rng.randint(1,10)
        h, vertical = 72*s*s, 144*n*v*v
        low = [b-h,b,b+h]
        cells = low+[z+vertical for z in low]
        if cells[0] <= bottom or cells[-1] > top:
            codes.append(0)
            continue
        failure = next((i+1 for i,z in enumerate(cells) if not isprime(z)), 0)
        if failure:
            codes.append(failure)
            continue
        colors = [int(jacobi_symbol(n,z)) for z in low]
        if len(set(colors)) != 1:
            codes.append(7)
            continue
        kappa = colors[0]
        assert abs(kappa) == 1 and len(set(cells)) == 6
        assert all(z%8==3 and gcd(z,n)==1 and int(jacobi_symbol(n,z))==kappa for z in cells)
        record = {"trial":trial,"b":b,"s":s,"v":v,"primes":cells,"kappa":kappa}
        try:
            points = ordinary_points(n, cells, kappa)
        except (ValueError, subprocess.SubprocessError) as exc:
            record["error"] = str(exc)
            codes.append(10)
        else:
            hits = any(1 < g < n for row in points for g in row["native_gcds"])
            codes.append(9 if hits else 8)
            record["channels"] = points
        record["outcome"] = OUTCOMES[codes[-1]]
        records.append(record)
    counts = Counter(codes)
    assert sum(counts.values()) == TRIALS and len(records) == sum(counts[k] for k in (8,9,10))
    return {"N":n, "T":top, "proposals":TRIALS,
            "counts":{name:counts[i] for i,name in enumerate(OUTCOMES)},
            "outcome_codes_sha256":digest(codes),
            "outcome_codes_zlib_base64":base64.b64encode(zlib.compress(codes,9)).decode("ascii"),
            "accepted_rectangles":records}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", nargs="?", type=Path, default=ROOT/"results.json")
    args = parser.parse_args()
    seed_bytes = (ROOT/"seeds.json").read_bytes()
    seeds = json.loads(seed_bytes)
    result = {"protocol_sha256":digest((ROOT/"protocol.txt").read_bytes()),
              "seeds_sha256":digest(seed_bytes),"source_sha256":digest(Path(__file__).read_bytes()),
              "outcome_code_labels":OUTCOMES,
              "panels":[panel(n,seeds[str(n)]) for n in NATIVE]}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    for p in result["panels"]:
        print(p["N"],p["counts"])


if __name__ == "__main__":
    main()
