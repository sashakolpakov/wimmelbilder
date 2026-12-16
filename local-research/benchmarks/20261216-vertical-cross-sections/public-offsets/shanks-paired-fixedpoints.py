"""Single-fibre fixed-point checks on the previously sealed powered graph inputs."""
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from time import time
import json
import sys

BASE=Path(__file__).resolve().parent
STEM="shanks-paired-fixedpoints"
MAIN=run_path(str(BASE/"shanks-paired-torsion.py"))
def dig(p):
    return sha256(p.read_bytes()).hexdigest()


def run():
    path=BASE/f"{STEM}-freeze.json"
    frozen=json.loads((BASE/"shanks-paired-projective-freeze.json").read_bytes())
    pins=[Path(__file__).resolve(),BASE/f"{STEM}-protocol.md",BASE/"shanks-paired-torsion.py",
          BASE/"shanks-paired-projective-freeze.json"]
    template=dict(rows=len(frozen["rows"]),sha256={p.name:dig(p) for p in pins})
    if sys.argv[1]=="freeze":
        with path.open("x") as out: print(json.dumps(template,indent=2),file=out)
        return
    assert json.loads(path.read_bytes())==template
    start=time()
    with (BASE/f"{STEM}-rows.jsonl").open("x") as out:
        for family,label,nn in frozen["rows"]:
            n=int(nn)
            f,x,s,s2,guards,orig=MAIN["prepare"](n)
            def auto(z):
                return (int(z[0])+int(z[1])*s+int(z[2])*s2)%f
            hits=[]; tests=0; powers=orig
            for j in (1,2):
                powers={i:(pow(u,n,f),pow(v,n,f)) for i,(u,v) in powers.items()}
                for i,zz in powers.items():
                    for l,(z,w) in enumerate(zip(zz,orig[i],strict=True)):
                        for k in range(3):
                            for inv in (0,1):
                                for sign in (1,-1):
                                    r=(z*w-sign if inv else z-sign*w)%f
                                    norm=MAIN["trilinear_norm"](r,x,f,n)
                                    g=gcd(n,norm);h=gcd(n,*(int(r[a]) for a in range(3)))
                                    assert g%h==0 and n%g==0
                                    if 1<g<n or 1<h<n:
                                        hits.append([j,i,l,k,inv,sign,str(g),str(h)])
                                    tests+=1
                            w=auto(w)
            print(json.dumps(dict(family=family,label=label,n=nn,tests=tests,hits=hits),
                             separators=(",",":")),file=out,flush=True)
    print(time()-start)


if __name__=="__main__":
    run()

