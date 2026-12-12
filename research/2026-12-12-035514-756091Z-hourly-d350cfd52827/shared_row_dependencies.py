"""Extend the fixed public prime rows and test every signed square-product basis relation."""
import argparse
import base64
import collections
import hashlib
import json
import math
from pathlib import Path
import subprocess
import zlib

from sympy import factorint, isprime, jacobi_symbol


HERE = Path(__file__).resolve().parent
INPUT_SHA = "3a67de54c85af7eefcf15f8a39bf6fe50ada2026e9d910b46deb074f77abdc43"
LABELS = ("composite_upper_left","composite_upper_middle","composite_upper_right",
          "solved_without_proper_gcd","solved_with_proper_gcd","solver_error")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def endpoints(n, low, high, color):
    labels = low+high
    cmd = [f"v={labels};if(!prod(i=1,#v,isprime(v[i])),error(\"prime check\"));addprimes(v);"]
    for j in (0,2):
        diag = [high[j],-low[j],-color]
        cmd.append(f"print(Vec(qfsolve(matdiagonal({diag}))));")
    p = subprocess.run(["gp","-q","-f"],input="\n".join(cmd)+"\n",
                       check=True,capture_output=True,text=True,timeout=30)
    if p.stderr.strip():
        raise ValueError(p.stderr.strip())
    points = [json.loads(line) for line in p.stdout.splitlines()]
    if len(points) != 2:
        raise ValueError("wrong number of PARI outputs")
    result = []
    for j,point in zip((0,2),points):
        if not isinstance(point,list) or len(point)!=3 or not math.gcd(*point):
            raise ValueError("missing projective point")
        content=math.gcd(*point)
        xyz=[z//content for z in point]
        if next(z for z in xyz if z)<0:
            xyz=[-z for z in xyz]
        x,y,z=xyz
        assert math.gcd(*xyz)==1 and high[j]*x*x-low[j]*y*y==color*z*z
        result.append({"lower":low[j],"upper":high[j],"point":xyz,
                       "native_gcds":[math.gcd(v,n) for v in xyz]})
    return result


def factor_column(column, n, color):
    x,y,z = column["point"]
    L=column["lower"]
    D=color*L*(x-y)*(x+y)
    assert D and (D-z*z)%n==0 and math.gcd(D,n)==1
    factors=collections.Counter({L:1})
    for t in (x-y,x+y):
        if abs(t)>1:
            factors.update({int(p):int(v) for p,v in factorint(abs(t)).items()})
    assert all(p < 2**64 and isprime(p) for p in factors)
    assert math.prod(p**a for p,a in factors.items()) == abs(D)
    column["signed_D"]=D
    column["D_factorization"]=[[p,a] for p,a in sorted(factors.items())]
    return [-1]*(D<0)+[p for p in sorted(factors) if factors[p]%2]


def analyze(n, columns):
    prime_bit={}
    pivots={}
    basis=[]
    for index,col in enumerate(columns):
        mask=0
        for P in col["odd_primes_with_sign"]:
            if P not in prime_bit: prime_bit[P]=len(prime_bit)
            mask |= 1<<prime_bit[P]
        relation = 1<<index
        while mask:
            lead=mask.bit_length()-1
            if lead not in pivots:
                pivots[lead]=(mask,relation)
                break
            m,r=pivots[lead]
            mask^=m;relation^=r
        if not mask:
            ids=[]
            while relation:
                bit=relation & -relation
                ids.append(bit.bit_length()-1)
                relation^=bit
            vals=[columns[j] for j in ids]
            D=math.prod(c["signed_D"] for c in vals)
            assert D>0
            root=math.isqrt(D)
            assert root*root==D
            R=root%n
            Z=math.prod(c["point"][2]%n for c in vals)%n
            assert (R*R-Z*Z)%n==0 and math.gcd(R,n)==1
            basis.append({"support":[c["id"] for c in vals],"positive_root_bits":root.bit_length(),
                          "positive_root_mod_N":R,"product_z_mod_N":Z,
                          "gcd_minus":math.gcd(Z-R,n),"gcd_plus":math.gcd(Z+R,n)})
    assert len(basis)+len(pivots)==len(columns)
    return {"columns":len(columns),"distinct_endpoints":len({(c["lower"],c["upper"]) for c in columns}),
            "rank":len(pivots),"nullity":len(basis),"nontrivial_basis_vectors":
            sum(any(1<r[k]<n for k in ("gcd_minus","gcd_plus")) for r in basis),"basis":basis}


def panel(source):
    n=source["N"]
    eligible=[row for row in source["six_prime_rectangles"] if row["outcome"].startswith("solved_")]
    rows=sorted({(row["b"],row["s"]) for row in eligible})
    per_row=[];all_columns=[];by_lower=collections.defaultdict(list)
    counters=collections.Counter()
    existing_seeds=sum(len(x["channels"]) for x in eligible)
    for b,s in rows:
        h=72*s*s
        low=[b-h,b,b+h]
        color=int(jacobi_symbol(n,low[1]))
        assert abs(color)==1 and all(isprime(v) and math.gcd(v,n)==1 and v%8==3 and int(jacobi_symbol(n,v))==color for v in low)
        observed=[]; codes=bytearray()
        for k in range(4,8193):
            high=[v+144*n*k*k for v in low]
            failure=next((j for j,v in enumerate(high) if not isprime(v)),None)
            if failure is not None:
                codes.append(failure);continue
            assert len(set(low+high))==6 and all(q%8==3 and q%n==p%n and math.gcd(q,n)==1 and int(jacobi_symbol(n,q))==color for p,q in zip(low,high))
            item={"k":k,"upper":high};observed.append(item)
            try: cols=endpoints(n,low,high,color)
            except (ValueError,subprocess.SubprocessError) as e:
                codes.append(5);item["error"]=str(e);continue
            direct=any(1<g<n for col in cols for g in col["native_gcds"])
            codes.append(4 if direct else 3)
            for side,col in zip(("left","right"),cols):
                col["id"]=f"{b}/{s}/{k}/{side}"
                gs=col["native_gcds"]
                counters["primitive_points"]+=1
                if any(1<g<n for g in gs): counters["direct_hit_points"]+=1
                if any(g==n for g in gs): counters["points_with_full_modulus_coordinate"]+=1
                if all(g==1 for g in gs):
                    col["odd_primes_with_sign"]=factor_column(col,n,color)
                    all_columns.append(col);by_lower[col["lower"]].append(col)
                    counters["unit_points"]+=1
            item["channels"]=cols
        freq=collections.Counter(codes)
        assert len(codes)==8189 and len(observed)==sum(freq[i] for i in [3,4,5])
        counters["eligible_upper_triples"]+=len(observed)
        counters["direct_hit_upper_triples"]+=freq[4]
        counters["solver_errors"]+=freq[5]
        per_row.append({"b":b,"s":s,"lower":low,"color":color,
                        "counts":{v:freq[k] for k,v in enumerate(LABELS)},
                        "outcomes_sha256":sha(codes),
                        "outcomes_zlib_base64":base64.b64encode(zlib.compress(codes,9)).decode(),
                        "prime_extensions":observed})
    all_lower=sorted({a for t in per_row for a in (t["lower"][0],t["lower"][2])})
    per_prime={str(L):analyze(n,by_lower[L]) for L in all_lower}
    return {"N":n,"source_eligible_rectangles":len(eligible),"source_channel_count":existing_seeds,
            "distinct_seed_rows":len(rows),"trials":len(rows)*8189,"counts":dict(counters),
            "rows":per_row,"by_lower_prime":per_prime,"combined":analyze(n,all_columns)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--source",type=Path,default=HERE/"source_census.json")
    parser.add_argument("--output",type=Path,default=HERE/"shared_row_results.json")
    args=parser.parse_args()
    data=args.source.read_bytes()
    assert sha(data)==INPUT_SHA
    panels=[panel(s) for s in json.loads(data)["panels"]]
    result={"source_census_sha256":INPUT_SHA,"protocol_sha256":sha((HERE/"protocol.txt").read_bytes()),
            "verifier_sha256":sha(Path(__file__).read_bytes()),"code_labels":LABELS,"panels":panels}
    args.output.write_text(json.dumps(result,indent=1)+"\n")
    for p in panels:
        print(p["N"],p["distinct_seed_rows"],p["counts"],
              {k:p["combined"][k] for k in ("columns","rank","nullity","nontrivial_basis_vectors")})


if __name__=="__main__":
    main()
