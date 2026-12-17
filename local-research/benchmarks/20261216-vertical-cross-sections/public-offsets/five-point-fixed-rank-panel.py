"""Same five-point sections with a fixed public Mordell-Weil rank-five subgroup."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from math import gcd, lcm
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("clocked", HERE/"five-point-n-clock.py")
clocked=importlib.util.module_from_spec(spec)
spec.loader.exec_module(clocked)
five=clocked.five
fixed=json.loads((HERE/"five-point-fixed-rank-basis.json").read_text())


def fixed_curve(n):
    d=fixed["d"]
    if five.three.check(2*d,n,"fixed discriminant") == n:
        return None
    origins=[]
    for pair in fixed["points"]:
        values=[]
        for name in ("x","y"):
            v=Fraction(pair[name])
            if five.three.check(v.denominator,n,"fixed rational denominator") == n:
                return None
            values.append(v.numerator*pow(v.denominator,-1,n)%n)
        x,y=values
        assert (y*y-x**3+d*d*x)%n==0
        origins.append((x,y))
    return 0,(-d*d)%n,origins


def run(n):
    five.curve=fixed_curve
    return clocked.run(n)


def child(row):
    family,label,n=row
    text=subprocess.check_output([sys.executable,"-I",str(Path(__file__).resolve()),n],
                                 cwd="/tmp",text=True)
    result=json.loads(text)
    if result["factor"] is not None:
        assert 1<result["factor"]<int(n) and int(n)%result["factor"]==0
    return dict(family=family,label=label,n=n,**result)


def panel():
    paths=[HERE/f for f in ("five-point-fixed-rank-basis.py","five-point-fixed-rank-basis.json",
            "five-point-fixed-rank-panel.py","five-point-section.py","five-point-n-clock.py",
            "three-point-section.py","three-point-section-manifest.json")]
    rows=json.loads(paths[-1].read_text())["rows"]
    frozen=dict(utc=datetime.now(timezone.utc).isoformat(),d=fixed["d"],
                clock="lcm(1..1021)*(n²−1)",width=16,rows=len(rows),
                comparator="five-point-n-clock-rows.jsonl, identical clock and width, interpolated curve",
                prediction="Compare all five-way and earlier proper gcds, including setup, on unchanged inputs. Rational independence excludes a universal signed linear relation among these five origins.",
                files={p.name:sha256(p.read_bytes()).hexdigest() for p in paths})
    with (HERE/"five-point-fixed-rank-freeze.json").open("x") as out:
        json.dump(frozen,out,indent=2);out.write("\n")
    with (HERE/"five-point-fixed-rank-rows.jsonl").open("x") as out, ThreadPoolExecutor(max_workers=4) as pool:
        for row in pool.map(child,rows):
            out.write(json.dumps(row)+"\n");out.flush()


if __name__=="__main__":
    if sys.argv[1:]==["panel"]:panel()
    else:print(json.dumps(run(int(sys.argv[1]))))
