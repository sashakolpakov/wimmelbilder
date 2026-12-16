"""Verify the n-dependent repeat and grade the retained order certificates."""
from collections import Counter
from hashlib import sha256
import importlib.util
import json
from math import gcd, lcm
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
def load(name):
    spec=importlib.util.spec_from_file_location("gradepart",HERE/name)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    grade=load("five-point-section-grade.py")
    inp=json.loads((HERE/"three-point-section-manifest.json").read_text())["rows"]
    path=HERE/"five-point-n-clock-rows.jsonl"
    rows=[json.loads(s) for s in path.read_text().splitlines()]
    assert [(r["family"],r["label"],r["n"]) for r in rows]==list(map(tuple,inp))
    checks=[]
    cnt=0
    for r in rows:
        if r["factor"]:
            other=json.loads(subprocess.run([sys.executable,"-I",str(HERE/"five-point-n-clock.py"),r["n"]],
                        capture_output=True,text=True,check=True,cwd="/tmp").stdout)
            assert all(other[k]==r[k] for k in ("factor","address","stage"))
            cnt+=1
            M=lcm(*range(1,1022))*(int(r["n"])**2-1)
            signed=grade.pari_check(r,5,M)
            if signed:
                checks.append(signed)
    result=dict(sha256=sha256(path.read_bytes()).hexdigest(),summary=grade.summarize(rows),
                verified_decimal_replays=cnt,pari_signed_checks=checks)
    if "--orders" in sys.argv:
        path=HERE/"five-point-order-clearance-rows.jsonl"
        os=[json.loads(s) for s in path.read_text().splitlines()]
        assert [r["n"] for r in os]==[r[2] for r in inp if r[0] in ("hard","solved","matched")]
        totals={}
        for fam in ("hard","solved","matched"):
            entries=[r for r in os if r["family"]==fam]
            for r in entries:
                n=int(r["n"])
                if r["status"]=="cleared":
                    assert r["order_strictly_above"]==8192**2 and gcd(n,int(r["resultant_residue"]))==1
                if r["factor"]:
                    assert 1<r["factor"]<n and n%r["factor"]==0
            totals[fam]=dict(count=len(entries),statuses=dict(Counter(r["status"] for r in entries)),
                             cpu=sum(r["cpu"] for r in entries))
        counts={}
        for d in range(16,0,-1):
            counts[d]=(16//d)**5-sum(counts[k] for k in range(2*d,17,d))
        result["order_certificate"]=dict(sha256=sha256(path.read_bytes()).hexdigest(),summary=totals,
            sum_address_gcds=sum(d*c for d,c in counts.items()),
            upper_per_cleared_semiprime=4*sum(d*c for d,c in counts.items())/(8192**2-55))
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
