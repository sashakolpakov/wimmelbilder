"""Check the all-sheet fixture with PARI's binary quadratic form solver."""
import argparse
import ast
import json
from math import gcd
from pathlib import Path
import subprocess


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census",type=Path)
    options=parser.parse_args()
    panel=next(p for p in json.loads(options.census.read_text())["panels"] if p["N"]==4087)
    modulus=panel["N"]
    row=next(r for r in panel["six_prime_rectangles"] if "channels" in r and all(gcd(t,modulus)==1 for c in r["channels"] for t in c["point"]))
    assert set(row["colors"])=={-1}
    left,center,right,upper_left,upper_center,upper_right=row["primes"]
    pairs={"left":(left,upper_left),"center":(center,upper_center),"right":(right,upper_right),
           "crossed":(left*upper_right,right*upper_left)}
    gp_program=[]
    for a,b in pairs.values():
        gp_program += [f"print(qfbsolve(Qfb(1,0,{modulus}),{a*b}*{d*d},1))" for d in range(1,15)]
    run=subprocess.run(["gp","-fq"],input="\n".join(gp_program)+"\n",text=True,capture_output=True,check=True)
    if run.stderr:
        raise RuntimeError(run.stderr)
    lines=iter(run.stdout.splitlines())
    output={7:{},14:{}}
    for name,(first,second) in pairs.items():
        c=first*second
        reference=first%modulus
        points=set()
        for d in range(1,15):
            for a,b in ast.literal_eval(next(lines)):
                assert gcd(a,b)==1 and a*a+modulus*b*b==c*d*d
                for sign in (-1,1):
                    root=sign*a*pow(d,-1,modulus)%modulus
                    points.add((sign*a,sign*b,d,root,gcd(root-reference,modulus),gcd(root+reference,modulus)))
            if d in output:
                output[d][name]={"total":len(points),"proper_split_points":sum(1 for *_,g,h in points if 1<g<modulus or 1<h<modulus),
                                 "native_roots":sorted({r[3] for r in points}),"points":sorted(points)}
    assert next(lines,None) is None
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    main()
