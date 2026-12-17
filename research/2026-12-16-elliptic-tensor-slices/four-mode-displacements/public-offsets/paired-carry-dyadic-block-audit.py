"""Verify the dyadic block polynomials. Optional post-grade computes scan ordinals only."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import subprocess

HERE=Path(__file__).resolve().parent
SEALED="b8db5c234df5294eacd8e302eb860a37229e179588fb648c2915f44b6a57b095"


def first_block(c, width, r, n):
    # Centers in order 0, +W, -W, +2W, -2W; return its zero-based index.
    res=(-c)%r
    found=[]
    for j in (res-2*r,res-r,res,res+r):
        if math.gcd(c+j,n)==n:
            continue
        cell=(j+width//2)//width
        found.append(2*abs(cell)-int(cell>0))
    return min(found)


def audit(keys=None):
    raw=(HERE/"paired-carry-dyadic-block-matched-hard.jsonl").read_bytes()
    from runpy import run_path
    run_path(str(HERE / "matched-section-replay-hash.py"))["verify"](HERE / "paired-carry-dyadic-block-matched-hard.jsonl")
    rows=list(map(json.loads,raw.splitlines()))
    manifest=json.loads((HERE/"ordinary-critical-cross-slice-freeze.json").read_text())["rows"]
    assert [r["n"] for r in rows]==[line[2] for line in manifest]
    expects=[]
    polys=[]
    graded=[]
    timings=[]
    for row,entry in zip(rows,manifest):
        n=int(row["n"])
        xs=list(map(int,row["contracted_x"]))
        assert len(xs)==6
        for level in row["levels"]:
            bits=level["dyadic_cosines"]
            width=1<<bits
            radius=width//2
            assert len(level["branches"])==16
            for idx,b in enumerate(level["branches"]):
                original=(xs[0]+sum((-1 if (idx>>k)&1 else 1)*xs[k+1] for k in range(4)))%n
                c=(original+xs[5])*pow(2*xs[5],-1,n)%n
                assert c==int(b["normalized_intercept"]) and original==int(b["intercept"])
                multipliers=list(map(int,b["combination"]))
                dim=len(multipliers)
                m=(dim-1)//2
                coefficients=[0]*dim
                for i,v in enumerate(multipliers):
                    deg=min(i,m)
                    for j in range(deg+1):
                        coefficients[max(0,i-m)+j]+=v*n**(m-deg)*math.comb(deg,j)*c**(deg-j)
                norm=sum(abs(v)*radius**j for j,v in enumerate(coefficients))
                assert norm==int(b["norm"]) and norm<(math.isqrt(n)//2)**m
                pol="Pol(["+",".join(map(str,reversed(coefficients)))+"])"
                polys.append(f"print(select(z->denominator(z)==1,Vec(nfroots(,{pol}))));")
                expects.append(sorted(map(int,b["integer_roots"])))
        level=row["levels"][-1]
        width=1<<level["dyadic_cosines"]
        timings.append(level["wall_seconds"])
        if keys:
            p,q=map(int,keys[entry[1]])
            assert p*q==n and min(p,q)>=math.isqrt(n)//2
            blocks=[min(first_block(int(b["normalized_intercept"]),width,r,n) for r in (p,q))
                    for b in level["branches"]]
            ordinal=min(16*cell+i+1 for i,cell in enumerate(blocks))
            graded.append(math.log2(ordinal))
    got=subprocess.run(["gp","-fq"],input="\n".join(polys)+"\n",text=True,
                       capture_output=True,check=True)
    assert not got.stderr and [sorted(json.loads(l)) for l in got.stdout.splitlines()]==expects
    result=dict(matched_inputs=len(rows),original_sealed_sha256=SEALED,replay_sha256=hashlib.sha256(raw).hexdigest(),
                polynomials_verified=len(polys),max_scale_polynomials=len(rows)*16,
                total_integer_roots=sum(map(len,expects)),
                total_wall_seconds=sum(r["wall_seconds"] for r in rows),
                maximum_scale_exponents=[r["levels"][-1]["dyadic_cosines"]+4 for r in rows],
                min_median_max_maxscale_seconds=[min(timings),median(timings),max(timings)],
                first_input_timings=[dict(log2_choices=l["dyadic_cosines"]+4,seconds=l["wall_seconds"])
                                     for l in rows[0]["levels"]])
    if keys:
        result["postgrade_log2_first_window_ordinal"]={
            "min":min(graded),"median":median(graded),"max":max(graded)}
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--grade-keys",type=Path)
    o=p.parse_args()
    print(json.dumps(audit(None if o.grade_keys is None else json.loads(o.grade_keys.read_text())),
                     indent=2))
