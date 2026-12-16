"""Six pairs on the exact four public points with conservative comparison-volume budgets."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path
from time import process_time,perf_counter
from flint import fmpz
import csv,hashlib,itertools,json,math

here=Path(__file__).resolve().parent
methods=run_path(str(here/"elliptic-hessian-boundary.py"))
affine_prefix,scan=methods["affine_prefix"],methods["scan"]

def solve(n,width):
    start=process_time();wall=perf_counter()
    affine_prefix.__globals__["J"]=width-1
    vals=[];events=[]
    for i in range(4):
        a,g=affine_prefix(n,i,1)
        mod=fmpz(n);prod=fmpz(1)
        for z in a:prod=prod*z%mod
        if prod.gcd(mod)!=1:
            j,G=next((j,G) for j,z in enumerate(a) if (G:=math.gcd(z,n))>1)
            g.append(["U-"+str(j),str(G)]);a=a[:j]
        vals.append(a);events.append(g)
    pairs={str(i)+str(j):scan(n,vals[i],vals[j]) for i,j in itertools.combinations(range(4),2)}
    self_hits=[scan(n,v,v,True) for v in vals]
    return dict(width=width,lengths=list(map(len,vals)),guards=events,pairs=pairs,self_returns=self_hits,cpu=process_time()-start,wall=perf_counter()-wall)

if __name__=="__main__":
    with (here/"elliptic-hessian-four-inputs.tsv").open() as f:
        rows=[r for r in csv.DictReader(f,delimiter="\t") if r["cohort"]=="fresh balanced" and r["id"].startswith("026-")]
    digest=hashlib.sha256((here/"elliptic-hessian-four-matched-pairs-protocol.md").read_bytes()).hexdigest()
    assert len(rows)==8
    with (here/"elliptic-hessian-four-matched-pairs.jsonl").open("w") as f:
        for row in rows:
            n=int(row["n"]);data=[solve(n,w) for w in [1673,4097]]
            for v in data:
                for t in list(v["pairs"].values())+v["self_returns"]:
                    for g,wit in t["factors"].items():
                        i,j,q,a,b=map(int,wit);g=int(g)
                        assert 1<g<n and g*q==n and math.gcd(a-b,n)==g
            print(json.dumps(dict(**row,budgets=data,protocol_sha256=digest),separators=(",",":")),file=f,flush=True)
    print("finished",len(rows))
