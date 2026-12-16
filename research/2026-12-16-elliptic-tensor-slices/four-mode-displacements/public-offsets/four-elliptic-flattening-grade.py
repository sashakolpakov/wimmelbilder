"""Check tensor rank, run the frozen determinant library on ordinary panels, and price matched controls."""
from pathlib import Path
import json
import runpy
from math import gcd
from itertools import combinations
from time import process_time
from hashlib import sha256
from flint import fmpz, fmpz_mat
from sympy.ntheory.ecm import _ecm_one_factor
from sympy.ntheory.factor_ import pollard_pm1

here=Path(__file__).resolve().parent
solver=runpy.run_path(str(here/"four-elliptic-flattening.py"))


def ranks(matrix, r):
    for k in (4,3,2,1):
        for rows in combinations(range(4),k):
            for cols in combinations(range(4),k):
                if fmpz_mat([[matrix[i,j] for j in cols] for i in rows]).det()%r:
                    return k
    return 0


def main():
    start=process_time()
    determinants=[(m,c,abs(solver["det"](values))) for m,c,values in solver["powers"](solver["D"])]
    assert len(determinants)==1728 and all(val for m,c,val in determinants)
    panels=(("hard",here/"user-rsa-28-decimals.tsv"),
            ("balanced",here/"elliptic-large-balanced.tsv"),
            ("known",here.parent.parent/"cubic-reproducibility-audit"/"known-rsa"/"N.tsv"),
            ("planted",here/"four-elliptic-flattening-constructed.tsv"))
    results={}
    for name,path in panels:
        inputs=[]
        for line in path.read_text().splitlines():
            label,sn=line.split()
            n=int(sn)
            hits=[(m,c,str(g)) for m,c,value in determinants if 1<(g:=gcd(value,n))<n]
            assert all(n%int(g)==0 for m,c,g in hits)
            inputs.append(dict(id=label,n=sn,hits=hits))
        results[name]=dict(panel_sha=sha256(path.read_bytes()).hexdigest(),rows=inputs)
    scored=json.loads((here/"four-elliptic-flattening-constructed-key.json").read_bytes())["rows"]
    blind=[json.loads(s) for s in (here/"four-elliptic-flattening-constructed.jsonl").read_text().splitlines()]
    for key,b,rcpt in zip(scored,blind,results["planted"]["rows"]):
        n,p,q=int(key["n"]),int(key["p"]),int(key["q"])
        assert p*q==n==int(b["n"])==int(rcpt["n"])
        m,c,v=next((m,c,v) for m,c,v in solver["powers"](solver["D"])
                         if m==key["m"] and c==key["c"])
        M=solver["matrix"](v,(0,1),(2,3))
        direct=next(x for x in rcpt["hits"] if x[:2]==(m,c))
        assert int(direct[2])==p
        first_hit=b["tensors"]["0123"]["0123"]
        assert int(first_hit["g"])==p and rcpt["hits"][0]==(first_hit["m"],first_hit["c"],str(p))
        min_residue=min(min((i*q)%p,(-i*q)%p) for i in range(1,65537))
        ecm=_ecm_one_factor(n,2000,50000,4,seed=20261216)
        pm1=pollard_pm1(n,B=4096,a=2)
        grade=dict(p_bits=p.bit_length(),q_bits=q.bit_length(),ratio=q/p,
                   minimum_linear_residue_bits=min_residue.bit_length(),
                   ranks=[ranks(M,p),ranks(M,q)],ECM_factor=ecm and str(ecm),pm1=pm1 and str(pm1),
                   lower_subset_hits=sum(bool(x) for s,x in b["tensors"].items() if len(s)<4),
                   alternative_partition_hits=[k for k in b["tensors"]["0123"] if k!="0123"],
                   scalar_gcds=b["scalar"])
        assert grade["ranks"][0]<4 and grade["ranks"][1]==4
        rcpt["grade"]=grade
        print(key["id"],n.bit_length(),grade,flush=True)
    print([(k,len(v["rows"]),sum(bool(x["hits"]) for x in v["rows"])) for k,v in results.items()])
    (here/"four-elliptic-flattening-grade.json").write_text(json.dumps(dict(
        settings=len(determinants),CPU=process_time()-start,panels=results),indent=2)+"\n")


if __name__=="__main__":
    main()
