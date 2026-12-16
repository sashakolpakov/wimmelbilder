"""Post-seal CM group sizes, exact Smith factors and fixed-hit discrete logs."""
from collections import Counter
from fractions import Fraction
from flint import fmpz
from hashlib import sha256
import json
from math import gcd, isqrt, lcm
from pathlib import Path
from statistics import median
import subprocess

HERE=Path(__file__).resolve().parent


def gp(code):
    r=subprocess.run(["gp","-q","-f"],input=code+"\n",text=True,capture_output=True,check=True)
    assert r.stderr=="",r.stderr
    return r.stdout.splitlines()


def main():
    src=HERE/"five-point-fixed-rank-rows.jsonl"
    evidence=json.loads((HERE/"five-point-fixed-rank-grade.json").read_text())
    assert sha256(src.read_bytes()).hexdigest()==evidence["rows_sha256"]
    matched=json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
    known=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    basis=json.loads((HERE/"five-point-fixed-rank-basis.json").read_text())
    D=basis["d"]
    base=lcm(*range(1,1022))
    table=[]
    bound=2**20
    prime_product=fmpz.primorial_ui(bound)
    for row in map(json.loads,src.read_text().splitlines()):
        f=row["family"]
        if f not in ("matched","solved"):continue
        n=int(row["n"]);M=base*(n*n-1)
        primes=list(map(int,matched[row["label"]] if f=="matched" else known[row["n"]]))
        assert primes[0]*primes[1]==n
        for r in primes:
            H=int(gp(f"r={r};E=ellinit([0,0,0,-{D}^2,0],r);print(ellcard(E));")[0])
            t=r+1-H
            if r%4==3:
                assert t==0
                d1=2
            else:
                assert t%2==0
                a=t//2
                b=isqrt(r-a*a)
                assert a*a+b*b==r
                d1=gcd(a-1,b)
            d2=H//d1
            assert d1*d2==H and d2%d1==0 and (r-1)%d1==0
            residual=[];lower=[]
            for v in range(1,17):
                k=v*M
                killed=gcd(d1,k)*gcd(d2,k)
                upper=gcd(H,k*gcd(k,r-1))
                assert upper%killed==0
                residual.append(str(H//killed));lower.append(str(H//upper))
            remain=fmpz(residual[0]); smooth=1
            while (g:=remain.gcd(prime_product))!=1:
                remain//=g
                smooth*=int(g)
            vals=[[z.numerator*pow(z.denominator,-1,r)%r for z in map(Fraction,(p["x"],p["y"]))]
                  for p in basis["points"]]
            flags=json.loads(gp(f"E=ellinit([0,0,0,{-D*D},0],{r});print(vector(5,i,ellmul(E,{vals}[i],{M*smooth})!=[0]));")[0])
            table.append(dict(actual_five_point_orders_have_prime_above_2pow20=flags,
                              residual_smooth_part=str(smooth),family=f,label=row["label"],r=str(r),H=str(H),trace=str(t),
                              group_invariants=[str(d1),str(d2)],residual_per_d=residual,
                              conservative_lower_per_d=lower))
    nums={}
    for f in ("matched","solved"):
        data=[r for r in table if r["family"]==f]
        bits=[int(r["residual_per_d"][0]).bit_length() for r in data]
        low=[int(r["conservative_lower_per_d"][0]).bit_length() for r in data]
        weak=min(data,key=lambda r:int(r["residual_per_d"][0]))
        nums[f]=dict(native_primes=len(data),
                     individual_points_with_proved_large_order_prime=sum(sum(r["actual_five_point_orders_have_prime_above_2pow20"]) for r in data),
                     native_groups_with_all_five_proved=sum(all(r["actual_five_point_orders_have_prime_above_2pow20"]) for r in data),supersingular=sum(r["trace"]=="0" for r in data),
                     exact_residual_bits=[min(bits),median(bits),max(bits)],
                     conservative_bits=[min(low),median(low),max(low)],
                     smallest_by_d1_label=weak["label"],smallest_residual=weak["residual_per_d"][0])
    # Independently recover the five discrete logs at the fresh 41-bit section hit.
    fresh=json.loads((HERE/"five-point-fixed-rank-verify.json").read_text())
    row=next(r for r in fresh["pari_signed_sections"] if r["policy"]=="fixed" and r["label"]=="unseen-41-1")
    n=int(row["n"]);M=base*(n*n-1)
    logs=[]
    for r in (row["g"], n//row["g"]):
        vals=[[z.numerator*pow(z.denominator,-1,r)%r for z in map(Fraction,(p["x"],p["y"]))] for p in basis["points"]]
        code=(f"E=ellinit([0,0,0,{-D*D},0],{r});V=vector(5,i,ellmul(E,{vals}[i],{M}));"
              "od=vector(5,i,ellorder(E,V[i]));mm=vecmax(od,&k);gg=V[k];"
              "ls=vector(5,i,elllog(E,V[i],gg,mm));print(od);print(ls);"
              "print(vector(5,i,ellmul(E,gg,ls[i])==V[i]));")
        ods,ls,verify=map(json.loads,gp(code))
        assert verify==[1]*5
        addr=row["address"]
        l=sum(x*y for x,y in zip(addr[:2],ls[:2]))%max(ods)
        rr=sum(x*y for x,y in zip(addr[2:],ls[2:]))%max(ods)
        logs.append(dict(r=str(r),orders=ods,logs=ls,left_log=l,right_log=rr))
    assert logs[0]["left_log"]==logs[0]["right_log"]
    assert (logs[1]["left_log"]-logs[1]["right_log"])%logs[1]["orders"][0] != 0
    assert (logs[1]["left_log"]+logs[1]["right_log"])%logs[1]["orders"][0] != 0
    output=dict(sealed_input_only_rows_sha256=evidence["rows_sha256"],graded_native_groups=table,
                summary=nums,one_verified_41_bit_hit_logs=logs)
    (HERE/"five-point-fixed-rank-cm-grade.json").write_text(json.dumps(output,indent=2)+"\n")
    print(nums,logs)


if __name__=="__main__":main()
