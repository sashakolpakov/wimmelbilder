"""Projective comparison of the two registered Shanks two-torsion rows."""
from collections import Counter
from hashlib import shake_256
import argparse
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time, time

from flint import fmpz


BASE=Path(__file__).resolve().parent
STEM="shanks-paired-projective"
PRIMARY=run_path(str(BASE/"shanks-paired-torsion.py"))
digest=PRIMARY["digest"]
BITS=(7,9,12,16,24,32)


def prime(b, slot, seq):
    for attempt in range(10000):
        msg=f"shanks-size-holdout-v1/{b}/{seq}/{slot}/{attempt}".encode("ascii")
        v=int.from_bytes(shake_256(msg).digest((b+15)//8),"big")
        x=2**b + ((v%(2**(b-1)))*2+1)
        if fmpz(x).is_prime():
            return x
    raise ValueError("prime stream exhausted")


def suite():
    frozen=json.loads((BASE/"shanks-paired-torsion-freeze.json").read_bytes())
    rows=[r for r in frozen["rows"] if r[0]=="exhaustive"]
    for b in BITS:
        used=set()
        for seq in range(20000):
            p,q=prime(b,0,seq),prime(b,1,seq)
            n=p*q
            if p==q or n in used:
                continue
            used.add(n)
            rows.append([f"bits-{b}",str(seq),str(n)])
            if len(used)==96:
                break
        assert len(used)==96
    rows.extend(r for r in frozen["rows"] if r[0] in ("solved","hard","matched"))
    return rows


def freeze():
    rows=suite()
    pins=[Path(__file__).resolve(),BASE/f"{STEM}-protocol.md",BASE/"shanks-paired-torsion.py",
          BASE/"shanks-paired-torsion-freeze.json"]
    data=dict(rows=rows,sha256={p.name:digest(p) for p in pins})
    dst=BASE/f"{STEM}-freeze.json"
    encoded=json.dumps(data,indent=2)+"\n"
    if dst.exists():
        assert dst.read_text()==encoded
    else:
        dst.write_text(encoded)
    return rows


def solve(n):
    t0=process_time()
    f,x,sigma,sigma2,guards,lanes=PRIMARY["prepare"](n)
    def cyc(v):
        return (int(v[0])+int(v[1])*sigma+int(v[2])*sigma2)%f
    def norm(v):
        return PRIMARY["trilinear_norm"](v,x,f,n)
    def report(v):
        return [str(gcd(n,norm(v))),str(gcd(n,*(int(v[k]) for k in range(3))))]
    powers=lanes
    out=[]
    for j in (1,2):
        powers={i:(pow(u,n,f),pow(v,n,f)) for i,(u,v) in powers.items()}
        for i,(u,v) in powers.items():
            b=(u*u+1)%f
            b_guard=gcd(norm(b),n)
            choices={"linked":v,"rotate":cyc(v)}
            if 1-i in powers:
                choices["swap"]=powers[1-i][1]
            for mode,read in choices.items():
                a=2*u*read%f
                z=report((a-b)%f)
                cross=(a*cyc(b)-b*cyc(a))%f
                projective=report(cross) if b_guard==1 else None
                out.append([j,i,mode,z,str(b_guard),projective])
    return dict(n=str(n),guards=guards,tests=out,cpu=process_time()-t0)


def run():
    f=json.loads((BASE/f"{STEM}-freeze.json").read_bytes())
    assert all(digest(BASE/k)==h for k,h in f["sha256"].items())
    start=time()
    with (BASE/f"{STEM}-rows.jsonl").open("x") as handle:
        for family,label,n in f["rows"]:
            row=solve(int(n))
            print(json.dumps(dict(family=family,label=label,**row),separators=(",",":")),file=handle,flush=True)
    print(time()-start)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("operation",choices=("freeze","run"))
    op=p.parse_args().operation
    if op=="freeze":
        print(Counter(r[0] for r in freeze()))
    else:
        run()

