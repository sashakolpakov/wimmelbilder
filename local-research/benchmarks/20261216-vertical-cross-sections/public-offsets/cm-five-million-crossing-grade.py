"""Grade the closed million-crossing panel and reproduce addresses independently."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz, fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
NAME="cm-five-million-crossing"


def lucas(n, base, index):
    ctx=fmpz_mod_poly_ctx(n)
    x=ctx.gen()
    f=x*x-5
    t=ctx(list(map(int,base)))
    def multiply(pair,other):
        # Evaluate in A[w]/(w²−t w+1), accumulating the coefficient pair.
        a,b=pair
        u,v=other
        return (a*u-b*v)%f, (a*v+b*u+b*v*t)%f
    val=(ctx([1]),ctx([0]))
    step=(ctx([0]),ctx([1]))
    while index:
        if index&1:
            val=multiply(val,step)
        index//=2
        if index:
            step=multiply(step,step)
    trace=(2*val[0]+val[1]*t)%f
    return int(trace[0]),int(trace[1])


def character(a,r):
    c=pow(a,(r-1)//2,r)
    return -1 if c==r-1 else c


def order_from_trace(r,base,bound):
    # A trace of a norm-one unit is 2 exactly at the identity.
    assert lucas(r,base,bound)==(2%r,0)
    order=bound
    for prime,_ in fmpz(bound).factor():
        p=int(prime)
        while order%p==0 and lucas(r,base,order//p)==(2%r,0):
            order//=p
    return order


def grade_agreement(r, scale, hit, left, right, bases):
    if not fmpz(r).is_probable_prime() or r in (2,3,5):
        return None
    (a,b),(c,d)=left,right
    e=1 if hit["orientation"]=="same" else -1
    (a0,b0),(c0,d0)=[tuple(map(int,base)) for base in bases]
    def orders(leftbase,rightbase,bounds):
        if r.bit_length()>35:
            return {}
        lo,ro=(order_from_trace(r,base,h) for base,h in zip((leftbase,rightbase),bounds,strict=True))
        common=lo//gcd(lo,hit["i"])
        assert common==ro//gcd(ro,hit["j"])
        return {"left_powered_order":lo,"right_powered_order":ro,"order_at_agreement":common}
    if character(5,r)==-1:
        assert (a-c)%r==0 and (b-e*d)%r==0
        endpoint=b%r==0 and a%r in (2,r-2)
        shape=character(-5,r)
        bound=r*r-shape
        return {"base_quadratic":"inert","endpoint":endpoint,"quartic_square_character":shape,
                **orders((a0,b0),(c0,e*d0),(bound,bound))}
    root=int(fmpz(5).sqrtmod(r))
    coincidences=[]
    for t in (root, -root):
        trace=(a+b*t)%r
        if trace!=(c+e*d*t)%r:
            continue
        ca=character(scale*(10+6*t),r)
        cb=character(scale*(10+6*e*t),r)
        endpoint=trace in (2,r-2)
        assert ca==cb or endpoint
        coincidences.append({"sqrt5":str(t%r),"trace":str(trace),"endpoint":endpoint,
                             "left_sheet_character":ca,"right_sheet_character":cb,
                             **orders(((a0+t*b0)%r,0),((c0+e*t*d0)%r,0),(r-ca,r-cb))})
    assert coincidences
    return {"base_quadratic":"split","sheets":coincidences}


def verify_section(n,scale,scale_record):
    hit=scale_record["section"]["hit"]
    diagnostic=None
    if hit is not None:
        (a,b),(c,d)=[lucas(n,base,hit[key]) for base,key in zip(scale_record["base_traces"],
                                                                   ("i","j"),strict=True)]
        diff=b-d if hit["orientation"]=="same" else b+d
        g=gcd(n,(a-c)**2-5*diff**2)
        assert 1<g<n and str(g)==hit["factor"] and n%g==0
        diagnostic=grade_agreement(g,scale,hit,(a,b),(c,d),scale_record["base_traces"])
    one=scale_record["single"]
    if one is not None:
        a,b=lucas(n,scale_record["base_traces"][int(one["center"]==8)],one["i"])
        g=gcd(n,(a-one["target"])**2-5*b*b)
        assert n%g==0 and 1<g<n and str(g)==one["factor"]
    return diagnostic


def main():
    manifest=json.loads((HERE/f"{NAME}-manifest.json").read_text())
    path=HERE/f"{NAME}-rows.jsonl"
    rows=list(map(json.loads,path.read_text().splitlines()))
    assert [[r["cohort"],r["label"],r["n"]]for r in rows]==manifest["rows"]
    prev={r["n"]:r for r in map(json.loads,(HERE/"cm-five-vertical-rows.jsonl").read_text().splitlines())}
    fresh_prime=run_path(str(HERE/f"{NAME}-panel.py"))["fresh_prime"]
    groups=defaultdict(Counter)
    positives=[]
    checked_old=0
    for row in rows:
        n=int(row["n"])
        g=groups[row["cohort"]]
        g["inputs"]+=1
        g["cpu_s"]+=row["cpu_s"]
        g["wall_s"]+=row["wall_s"]
        g["signed_pair_slots_per_scale"]+=2*row["width"]**2
        all_hits={}
        if row["cohort"]=="fresh":
            i=int(row["label"].split("-")[-1]);bits=27+i%8
            p=fresh_prime(i,0,bits,None);q=fresh_prime(i,1,bits,p)
            assert p*q==n and p!=q
        for s,out in row["scales"].items():
            if "section" not in out:
                assert any(int(v)!=1 for v in out["setup_gcds"])
                continue
            if row["n"] in prev:
                ref=prev[row["n"]]["traces"][s]["lifted"]
                for label,actual in zip(("6","8"),out["base_traces"],strict=True):
                    assert actual==list(map(str,ref[label]))
                    checked_old+=1
            local=verify_section(n,int(s),out)
            h=out["section"]["hit"]
            single=out["single"]
            if single:
                g["single_"+s]+=1
            if h:
                g["section_"+s]+=1
            if h and not single:
                g["section_only_over_own_single_"+s]+=1
            if h or single or any(1<int(f)<n for f in out["setup_gcds"]):
                all_hits[s]={"section":h,"one_trace":single,"setup":out["setup_gcds"],
                             "local_section":local}
        one,two=[bool(row["scales"][s].get("section",{}).get("hit")) for s in ("1","3")]
        singles=any(v.get("single") for v in row["scales"].values())
        g["joint_sections"]+=int(one and two)
        g["scale_1_exclusive_section"]+=int(one and not two)
        g["scale_3_exclusive_section"]+=int(two and not one)
        g["any_section_no_single_anywhere"]+=int((one or two) and not singles)
        g["only_scale_1_section_no_single_anywhere"]+=int(one and not two and not singles)
        if all_hits:
            positives.append({"cohort":row["cohort"],"label":row["label"],"n":str(n),"hits":all_hits})
    fields={"run_sha256":sha256(path.read_bytes()).hexdigest(),"rows":len(rows),"groups":groups,
            "previous_powered_traces_identical":checked_old,"positive_records":positives,
            "cpu_s":sum(r["cpu_s"] for r in rows),"wall_s":sum(r["wall_s"] for r in rows)}
    print(json.dumps(fields,indent=2))


if __name__=="__main__":
    main()
