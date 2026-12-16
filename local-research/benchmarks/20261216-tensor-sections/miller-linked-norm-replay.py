"""Check the 2-isogeny distribution relation before powering, at the frozen shared points."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
from math import prod
import json


HERE=Path(__file__).resolve().parent


def one(row, m):
    bench=m["bench"]
    n=int(row["n"])
    found=[]
    for attempt in range(128):
        u,v,a=(bench.draw(n,"linked-isogeny",attempt,j) for j in range(3))
        try:
            bench.require_unit(u*(u-a),n,found,"construct linked point")
            b=(u-v*v*pow(u*(u-a),-1,n))%n
            bench.require_unit(a*b*(a-b),n,found,"distinct torsion")
            roots=(0,a,b)
            base=(-(a+b)%n,a*b%n)
            pts=m["multiples"]((u,v),base,n,found)
            values=[]
            for i in range(1,7):
                P,Q=pts[i],pts[69+2*i]
                first=m["miller"](P,Q,base,n,found)
                PD=m["double"](P,base,n,found)[0]
                QD=m["double"](Q,base,n,found)[0]
                doubled=m["miller"](PD,QD,base,n,found)
                quotients=[]
                for s in roots:
                    pb,ab=m["quotient"](P,roots,s,n,found)
                    qb,_=m["quotient"](Q,roots,s,n,found)
                    quotients.append(m["miller"](pb,qb,ab,n,found))
                left=prod(quotients)%n
                right=first*first*doubled%n
                assert left==right
                values.append((first,doubled,quotients,left,right))
            payload=json.dumps(values,separators=(",",":")).encode()
            return dict(label=row["label"],cohort=row["cohort"],n_sha256=sha256(row["n"].encode()).hexdigest(),
                        chosen_attempt=attempt,full_agreements=len(values),setup_factors=found,
                        raw_evaluation_sha256=sha256(payload).hexdigest())
        except bench.BadChart:
            continue
    raise ArithmeticError("no regular common chart")


def main():
    linked=run_path(str(HERE/"miller-linked-isogeny.py"))
    base=json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    matched=json.loads((HERE/"six-isogeny-neighbor-inputs.json").read_text())
    rows=[r for r in base if r["cohort"] in ("hard","solved")]
    rows.extend(r for r in matched if r["cohort"]=="matched")
    assert len(rows)==84
    for row in rows:
        print(json.dumps(one(row,linked)),flush=True)


if __name__=="__main__":
    main()
