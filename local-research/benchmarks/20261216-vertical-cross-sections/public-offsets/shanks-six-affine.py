"""Single determinant on the whole registered six-fibre orbit."""
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time,time
import json
import sys

HERE=Path(__file__).resolve().parent
NAME="shanks-six-affine"
PRIMARY=run_path(str(HERE/"shanks-paired-torsion.py"))
MANIFEST=HERE/"shanks-paired-projective-freeze.json"


def dig(p):
    return sha256(p.read_bytes()).hexdigest()


def solve(n):
    tic=process_time()
    f,x,s,s2,guards,lanes=PRIMARY["prepare"](n)
    def rotate(v):
        return (int(v[0])+int(v[1])*s+int(v[2])*s2)%f
    powers=lanes
    records=[]
    for j in (1,2):
        powers={i:(pow(u,n,f),pow(v,n,f)) for i,(u,v) in powers.items()}
        for i,(u,v) in powers.items():
            b=(u*u+1)%f
            b0,b1,b2=[int(b[k]) for k in range(3)]
            choices={"linked":v,"rotate":rotate(v)}
            if 1-i in powers: choices["swap"]=powers[1-i][1]
            for mode,other in choices.items():
                a=2*u*other%f
                a0,a1,a2=[int(a[k]) for k in range(3)]
                h=(b1*a2-b2*a1)%n
                scale=gcd(n,h,b0*a1-b1*a0,b0*a2-b2*a0)
                vals=[gcd(n,h),gcd(n,a1,a2),gcd(n,b1,b2),scale]
                assert all(n%v==0 for v in vals)
                records.append([j,i,mode,str(h),list(map(str,vals))])
    return {"n":str(n),"guards":guards,"records":records,"cpu":process_time()-tic}


def main():
    plan=json.loads(MANIFEST.read_bytes())["rows"]
    files=[Path(__file__).resolve(),HERE/f"{NAME}-protocol.md",MANIFEST,HERE/"shanks-paired-torsion.py"]
    state={"num_rows":len(plan),"pins":{p.name:dig(p) for p in files}}
    freeze=HERE/f"{NAME}-freeze.json"
    if sys.argv[1]=="freeze":
        with freeze.open("x") as out:print(json.dumps(state,indent=2),file=out)
        return
    assert json.loads(freeze.read_bytes())==state
    tic=time()
    with (HERE/f"{NAME}-rows.jsonl").open("x") as out:
        for family,label,n in plan:
            print(json.dumps(dict(family=family,label=label,**solve(int(n))),separators=(",",":")),file=out,flush=True)
    print(time()-tic)


if __name__=="__main__":
    main()

