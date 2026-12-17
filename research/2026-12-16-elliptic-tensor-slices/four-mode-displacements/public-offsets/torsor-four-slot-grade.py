"""Grade sealed four-slot receipts on their native fields using the affine group law."""
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from math import gcd, prod
from pathlib import Path
from runpy import run_path
from tempfile import NamedTemporaryFile

import numpy as np

HERE = Path(__file__).resolve().parent
raw = HERE/"torsor-four-slot-rows.jsonl"
records = list(map(json.loads,raw.read_text().splitlines()))
assert records[-1]["kind"]=="complete" and records[-1]["rows"]==180
reports = run_path(str(HERE/"torsor-tensor-bilinear.py"))
menu, curve = reports["MENU"], reports["JUMP"]
key_path = HERE.parents[1]/"cubic-reproducibility-audit"/"known-rsa"/"grading-key.json"
key = {int(r['p'])*int(r['q']):(int(r['p']),int(r['q'])) for r in json.loads(key_path.read_text())}


def check_modulus(row, primes):
    n = int(row["n"])
    assert prod(primes)==n
    small = row["cohort"].startswith("fresh")
    models = {"square":[[],[]], "torsor":[[],[]]}
    for seed in range(4):
        b,d,x,y,_ = reports["WALK"]["program"](n,seed)
        c = (d-b*x*x-y*y+x*x*y*y)*pow(x*y,-1,n)%n
        A,C = curve["jacobian_curve"](n,1,b,c,d)
        XY = curve["phi"]((x,y),1,b,c,n)
        axes = []
        singular = gcd(A*A-4*C,n)!=1
        for r in primes:
            origin = tuple(v%r for v in XY)
            P = curve["field_scale"](reports["M"],origin,A%r,C%r,r) if not singular else None
            vals = []
            if P and P[0]:
                step = curve["field_add"](P,P,A%r,C%r,r)
                Q=P
                for j in range(32):
                    vals.append(Q[0] if Q and Q[0] else None)
                    Q=curve["field_add"](Q,step,A%r,C%r,r)
            axes.append(vals)
        eligible = [j for j,(x1,x2) in enumerate(zip(*axes)) if x1 and x2]
        assert len(eligible)==row["live_depths"][seed]
        for i,r in enumerate(primes):
            bank={j: axes[i][j]*pow(b,-1,r)%r for j in eligible}
            assert all(pow(v,(r-1)//2,r)==1 for v in bank.values())
            models["torsor"][i].append(bank)
            squares={j:pow(reports["retry_unit"](n,"square",seed,j)[0],2,r) for j in eligible}
            models["square"][i].append(squares)
    probabilities={}
    for kind, fields in models.items():
        seen_by_scale=defaultdict(list)
        prob=Fraction()
        for r, banks in zip(primes,fields):
            left={x*y%r for x in banks[0].values() for y in banks[1].values()}
            right={x*y%r for x in banks[2].values() for y in banks[3].values()}
            for name, result in row[kind]["tests"].items():
                scale=int(result["scale"])%r
                if any(scale*x%r in left for x in right):
                    seen_by_scale[name].append(r)
                witness=result["witness"]
                if witness:
                    slots=[bank[j] for bank,j in zip(banks,witness["depths"],strict=True)]
                    value=(slots[0]*slots[1]-scale*slots[2]*slots[3])%r
                    assert value==int(witness["difference"])%r
                    assert (not value)==(int(result["product_gcd"])==r)
                    lower={mask for mask in range(15) if (
                        prod(slots[i] for i in (0,1) if mask & 1<<i)
                        -scale*prod(slots[i] for i in (2,3) if mask & 1<<i))%r==0}
                    assert lower=={k for k,g in witness["proper_restrictions"] if int(g)==r}
            if small and left and right:
                # The factors have at most 32 bits. The uint64 products fit exactly.
                a=np.array(list(left),dtype=np.uint64)
                b=np.array([pow(x,-1,r) for x in right],dtype=np.uint64)
                count=len(np.unique((a[:,None]*b[None,:])%np.uint64(r)))
                prob+=Fraction(count,r-1)
        for s,result in row[kind]["tests"].items():
            assert len(seen_by_scale[s])<=1 and prod(seen_by_scale[s])==int(result["product_gcd"])
        if small: probabilities[kind]=[prob.numerator,prob.denominator]
    return probabilities


def main():
    rows=[]
    for row in records[1:-1]:
        cohort=row['cohort']
        if cohort=='solved':
            primes=key[int(row['n'])]
        elif cohort.startswith('fresh'):
            _,bits,i=row['label'].split('-')
            p=menu['fresh_prime'](int(bits),int(i),0)
            q=menu['fresh_prime'](int(bits),int(i),1,excluded=p)
            primes=(p,q)
        else:
            continue
        exact=check_modulus(row,primes)
        rows.append({"label":row["label"],"cohort":cohort,"fresh_scale_probability":exact,
                     "fresh_scale_upper_bound":min(1, float(sum(Fraction(row["torsor"]["tuples_per_scale"], p-1) for p in primes)))})
    obj={"blind_receipt_sha256":hashlib.sha256(raw.read_bytes()).hexdigest(),
         "rows":rows}
    with NamedTemporaryFile("w", dir=HERE, prefix="torsor-four-slot-grade-",
                            suffix=".tmp", delete=False) as output:
        json.dump(obj,output,separators=(",",":"))
        output.write("\n")
    Path(output.name).replace(HERE/"torsor-four-slot-grade.json")


if __name__=="__main__":
    main()
