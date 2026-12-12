"""Check the two row-progression and middle-column conics for a supplied local-grid fixture JSON."""
import json
from pathlib import Path
from math import gcd, prod
import subprocess
import sys

def check(path):
    bank=json.loads(Path(path).read_text())
    atoms=bank["grouped_known_primes"]
    a,b,c,d,e,f=map(prod,atoms)
    forms=[(a,-2*b,c),(d,-2*e,f),(e,-b,-1)]
    lines=[f"addprimes({[p for pair in atoms for p in pair]});"]
    for diag in forms:
        lines.append(f"print(Vec(qfsolve(matdiagonal({list(diag)}))));")
    run=subprocess.run(["gp","-q","-f"],input="\n".join(lines)+"\n",
                       text=True,check=True,capture_output=True)
    assert not run.stderr.strip()
    points=[json.loads(ln) for ln in run.stdout.splitlines()]
    assert len(points)==3
    for form,xyz in zip(forms,points):
        assert gcd(*xyz)==1 and sum(c*t*t for c,t in zip(form,xyz))==0
    return {"N":bank["N"],"c":bank["target"],"tau":bank["tag"],"diagonals":forms,"points":points}

if __name__=="__main__":
    print(json.dumps([check(name) for name in sys.argv[1:]],indent=2))
