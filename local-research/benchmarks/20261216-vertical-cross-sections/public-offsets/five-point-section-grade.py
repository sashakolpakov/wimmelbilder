"""Post-seal grading, independent PARI verification and exact incidence upper bounds."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import gcd, isqrt, lcm, log2
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
def load(name):
    spec = importlib.util.spec_from_file_location("section", HERE/name)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

FIVE = load("five-point-section.py")
THREE = FIVE.three


def pari_check(row, arity, clock):
    n, g = int(row["n"]), row["factor"]
    assert 1 < g < n and n % g == 0
    if arity == 3:
        a,b,P = THREE.curve(n, "primary")
        if row["stage"] == "triple":
            i,j,k = row["address"]
            index = [i,j,k]
        elif row["stage"] == "pair":
            left,right,i,j = row["address"]
            index = [0,0,0]
            index[left], index[right] = i, -j
        else:
            return None
    else:
        if not row["stage"].startswith("arity"):
            return None
        a,b,P = FIVE.curve(n)
        index = row["address"]
    x,y = P[0]
    c = (y*y-((x+a)*x+b)*x) % n
    scores = []
    orders = []
    for r in (g, n//g):
        code = [f"E=ellinit([0,{a%r},0,{b%r},{c%r}],{r});"]
        for h, (point, k) in enumerate(zip(P,index)):
            x,y=point
            code.append(f"p{h}=ellmul(E,[{x%r},{y%r}],{clock*abs(k)});")
        if arity==3 and row["stage"]=="pair":
            ix = [j for j,k in enumerate(index) if k]
            code.append(f"left=p{ix[0]};right=p{ix[1]};")
        elif arity==3:
            code.append("left=elladd(E,p0,p1);right=p2;")
        else:
            code.append("left=elladd(E,p0,p1);right=elladd(E,elladd(E,p2,p3),p4);")
        code.append("print([left==right,left==ellneg(E,right),ellcard(E)]);")
        proc = subprocess.run(["gp","-q","-f"],input="".join(code)+"\n",
                              capture_output=True,text=True,check=True)
        positive,negative,order = json.loads(proc.stdout)
        scores.append([positive,negative])
        orders.append(order)
    assert any(scores[0]) and (not any(scores[1]) or scores[0] != scores[1]), (row,scores)
    return dict(label=row["label"],n=n,g=g,address=row["address"],curve_orders=orders,orientations=scores)


def native_bound(r, clock):
    # Hasse lower bound on group size, with 55 points of interpolation slack.
    population = r+1-2*(isqrt(r)+1)-55
    counts = {}
    bound = Fraction(0)
    for g in range(16,0,-1):
        count = (16//g)**5 - sum(counts[j] for j in range(2*g,17,g))
        counts[g] = count
        scale = clock*g
        bound += Fraction(2*count*scale*gcd(scale,r-1),population)
    assert sum(counts.values())==16**5
    return min(Fraction(1),bound)


def summarize(rows):
    by = defaultdict(list)
    for r in rows:
        by[r["family"]].append(r)
    return {f:dict(count=len(rs),splits=sum(bool(r["factor"]) for r in rs),
                   stages=dict(Counter(r["stage"] for r in rs)),
                   cpu=sum(sum(r["cpu"].values()) for r in rs)) for f,rs in by.items()}


def main():
    high = "--clock" in sys.argv
    paths = ["five-point-clock-rows.jsonl"] if high else [
        "three-point-section-baseline.jsonl","three-point-section-repeat.jsonl",
        "five-point-section-rows.jsonl"]
    result = {}
    for path in paths:
        raw = (HERE/path).read_bytes()
        rows = [json.loads(s) for s in raw.splitlines()]
        assert len(rows)==(96 if "baseline" in path else 24 if "repeat" in path else 120)
        clock = lcm(*range(1,1022 if high else 44))
        checks = []
        replayed = []
        for row in rows:
            if not row["factor"]:
                continue
            prog = ("five-point-clock-repeat.py" if high else
                    "three-point-section.py" if path.startswith("three") else "five-point-section.py")
            proc = subprocess.run([sys.executable,"-I",str(HERE/prog),row["n"]],cwd="/tmp",
                                  capture_output=True,text=True,check=True)
            other = json.loads(proc.stdout)
            assert [row[k] for k in ("factor","address","stage")] == [other[k] for k in ("factor","address","stage")]
            replayed.append(row["label"])
            check = pari_check(row,3 if path.startswith("three") else 5,clock)
            if check:
                checks.append(check)
        result[path]=dict(sha256=sha256(raw).hexdigest(),summary=summarize(rows),
                          decimal_replays=replayed,independent_pari=checks)
        if path=="five-point-section-rows.jsonl":
            holdouts = [r for r in rows if r["family"]=="new"]
            result["scalar_control"] = dict(count=len(holdouts),splits=sum(bool(r["scalar"]["factor"]) for r in holdouts),
                   cpu=sum(r["scalar"]["cpu"] for r in holdouts),allowance=sum(r["scalar_allowance"] for r in holdouts))
    if not high:
        known = json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
        matched = json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
        bounds = defaultdict(list)
        for r in rows:
            if r["family"] not in ("matched","solved"):
                continue
            primes = list(map(int,matched[r["label"]] if r["family"]=="matched" else known[r["n"]]))
            assert primes[0]*primes[1]==int(r["n"])
            bounds[r["family"]].append(min(Fraction(1),sum(native_bound(p,THREE.CLOCK) for p in primes)))
        result["random_five_point_interior"] = {c:dict(count=len(vals),
                expected_hits_upper=float(sum(vals)),log2_upper=log2(float(sum(vals))))
                for c,vals in bounds.items()}
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
