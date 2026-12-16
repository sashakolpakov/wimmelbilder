"""Audit every nontrivial signed 24-fold self-power of the first already powered torus slot."""

from hashlib import sha256
from math import gcd
from pathlib import Path
from time import process_time
import json


HERE=Path(__file__).resolve().parent


def multiply(u,v,n,D):
    a,b=u
    c,d=v
    return (a*c+D*(b*d%n))%n,(a*d+b*c)%n


def grade(slot,n,D):
    u=tuple(map(int,slot))
    assert (u[0]*u[0]-D*u[1]*u[1])%n==1
    square=multiply(u,u,n,D)
    value=(1,0)
    proper=[]
    global_hits=[]
    for j in range(1,13):
        value=multiply(value,square,n,D)
        g=gcd(value[0]-1,n)
        if g==n:
            assert value[1]==0
            global_hits.append(2*j)
        elif g>1:
            assert n%g==0 and value[1]%g==0
            proper.append(dict(net_exponent=2*j,divisor=str(g)))
    return dict(nontrivial_abs_exponents=12,proper_gcds=proper,global_identities=global_hits)


def main():
    start=process_time()
    out=[]
    input_digests={}
    for cohort in ("hard","solved","matched"):
        path=HERE/f"miller-relative-{cohort}-lanes.jsonl"
        raw=path.read_bytes()
        input_digests[cohort]=sha256(raw).hexdigest()
        rows=[json.loads(v) for v in raw.splitlines()]
        assert len(rows)==28
        for row in rows:
            n,D=int(row["n"]),int(row["D"])
            out.append(dict(label=row["label"],cohort=cohort,n_sha256=sha256(row["n"].encode()).hexdigest(),
                            **{s:grade(row[s][0],n,D) for s in ("curves","torus")}))
    print(json.dumps(dict(source_files=input_digests,input_only=True,inputs=84,
        total_gcds=84*2*12,omitted_identity="net exponent zero always gives n",
        rows=out,cpu_seconds=process_time()-start),indent=2))


if __name__=="__main__":
    main()
