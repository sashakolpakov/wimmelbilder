"""Post-seal full native incidence census for every five-way written combination."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import json
from math import lcm
from pathlib import Path
import subprocess

HERE=Path(__file__).resolve().parent


def one(args):
    row, n, basis=args
    r=int(row["r"]);d=basis["d"]; M=lcm(*range(1,1022))*(n*n-1)
    points=[[z.numerator*pow(z.denominator,-1,r)%r for z in map(Fraction,(p["x"],p["y"]))] for p in basis["points"]]
    code=(f"E=ellinit([0,0,0,{-d*d},0],{r});pp=vector(5,i,ellmul(E,{points}[i],{M}));"
          "tt=matrix(5,16,i,j,ellmul(E,pp[i],j));"
          "ab=Set(vector(256,t,u=elladd(E,tt[1,1+(t-1)\\16],tt[2,1+(t-1)%16]);if(#u==1,-1,lift(u[1]))));"
          "right0=vector(256,t,elladd(E,tt[3,1+(t-1)\\16],tt[4,1+(t-1)%16]));"
          "abc=Set(vector(4096,t,u=elladd(E,right0[1+(t-1)\\16],tt[5,1+(t-1)%16]);if(#u==1,-1,lift(u[1]))));"
          "print([#ab,#abc,#setintersect(ab,abc)]);")
    proc=subprocess.run(["gp","-q","-f"],input=code+"\n",text=True,capture_output=True,check=True)
    assert proc.stderr=="",proc.stderr
    l,rr,hit=json.loads(proc.stdout)
    return dict(family=row["family"],label=row["label"],r=str(r),left_distinct=l,right_distinct=rr,common_abscissas=hit)


if __name__=="__main__":
    grade=json.loads((HERE/"five-point-fixed-rank-cm-grade.json").read_text())
    basis=json.loads((HERE/"five-point-fixed-rank-basis.json").read_text())
    inputs={(x["family"],x["label"]):int(x["n"]) for x in map(json.loads,(HERE/"five-point-fixed-rank-rows.jsonl").read_text().splitlines())}
    args=[(r, inputs[r["family"],r["label"]],basis) for r in grade["graded_native_groups"]]
    with ThreadPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(one,args))
    assert len(rows)==112
    out=dict(signed_tuple_convention="x(P1+P2) comparison with x(P3+P4+P5), indices 1..16, infinity sentinel -1",native_rows=rows)
    (HERE/"five-point-fixed-rank-native-crossings.json").write_text(json.dumps(out,indent=2)+"\n")
    print(len(rows),sum(bool(r["common_abscissas"]) for r in rows),min(r["left_distinct"] for r in rows),min(r["right_distinct"] for r in rows))
