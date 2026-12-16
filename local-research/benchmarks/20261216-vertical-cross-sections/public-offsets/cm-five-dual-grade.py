"""Verify public diagonal residues against the quartic and review local field incidence."""

from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from math import gcd,lcm,prod
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import json

from flint import fmpz,fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
SECOND=run_path(str(HERE/"cm-five-dual-panel.py"))


def norm_test(z,n):
    a,b=map(int,z)
    return ((a-2)**2+80*b*b)%n


def direct(n,c,L):
    ctx=fmpz_mod_poly_ctx(n)
    x=ctx.gen()
    F=x**4-20*x**2-80
    a=c**4-20*c*c-80
    u=((c+x)**2*(c*c+x*x-20)*pow(a,-1,n))%F
    first=pow(u,L,F)
    both=[first,pow(first,n**4-1,F)]
    return [(20*(12*int(y[2]))**2)%n for y in both]


def chi(v,r):
    z=pow(v%r,(r-1)//2,r)
    return 1 if z==1 else 0 if z==0 else -1


def add(x,y,r):
    return ((x[0]+y[0])%r,(x[1]+y[1])%r)


def mul(x,y,r):
    return ((x[0]*y[0]-80*x[1]*y[1])%r,(x[0]*y[1]+x[1]*y[0])%r)


def cheb(z,k,r):
    a,b=(2,0),z
    minus=(-z[0],-z[1])
    for bit in bin(k)[2:]:
        v=add(mul(a,b,r),minus,r)
        if bit=='1':
            a,b=v,add(mul(b,b,r),(-2,0),r)
        else:
            a,b=add(mul(a,a,r),(-2,0),r),v
    return a


def native_identity(z,k,r):
    if r<2**32:
        return cheb(z,k,r)==(2,0)
    a,b=z
    if b==0 and a in (2,r-2):
        return a==2 or k%2==0
    ctx=fmpz_mod_poly_ctx(r)
    x=ctx.gen()
    if b==0:
        base=x*x-a*x+1
    else:
        # The dual quadratic is inert here, so all four conjugate roots must agree.
        base=x**4-2*a*x**3+(a*a+80*b*b+2)*x*x-2*a*x+1
    return pow(x,k,base)==ctx.one()


def branches(r,t):
    sg=chi(-5,r)
    if sg==-1:
        return [(None,r*r-chi(5,r))]
    s=4*t*int(fmpz(-5).sqrtmod(r))%r
    return [(v,r-chi(20*t+2*v,r)) for v in (s,-s%r)]


def case_grade(n,r,c,t,L,small):
    den=c**4-20*t*c*c-80*t*t
    if den%r==0:
        return []
    inv=pow(den,-1,r)
    a=2*(c**4+20*t*c*c-80*t*t)*inv%r
    b=8*c*c*inv%r
    result=[]
    # Represent s^2=-80t² as t times the fixed square root of -80.
    for root,M in branches(r,t):
        z=(a,b*t%r) if root is None else ((a+root*b)%r,0)
        e=L*(n**4-1)
        zsm=native_identity(z,L%M,r)
        zli=native_identity(z,e%M,r)
        assert native_identity(z,M,r)
        row=dict(group_order=str(M),smooth_identity=zsm,lifted_identity=zli,
                 smooth_group_image=str(M//gcd(M,L)),lifted_group_image=str(M//gcd(M,e)))
        if small:
            order=M
            for key,power in fmpz(M).factor():
                prime=int(key)
                for _ in range(power):
                    if cheb(z,order//prime,r)!=(2,0):
                        break
                    order//=prime
            assert cheb(z,order,r)==(2,0)
            assert (L%order==0)==row["smooth_identity"] and (e%order==0)==row["lifted_identity"]
            row.update(exact_order=str(order),after_n4_minus1=str(order//gcd(order,n**4-1)))
        result.append(row)
    return result


def read_and_check(path,digest):
    s=path.read_bytes()
    assert sha256(s).hexdigest()==digest
    return [json.loads(line) for line in s.splitlines()]


def main():
    ap=ArgumentParser()
    ap.add_argument("original_hash");ap.add_argument("second_hash")
    args=ap.parse_args()
    original=read_and_check(HERE/"cm-five-vertical-rows.jsonl",args.original_hash)
    second=read_and_check(HERE/"cm-five-dual-rows.jsonl",args.second_hash)
    assert len(second)==len(original)==137
    for a,b in zip(original,second,strict=True):
        assert (a["family"],a["label"],a["n"])==(b["family"],b["label"],b["n"])
    initial=lcm(*range(1,257))
    L=SECOND["SMOOTH"]
    keys=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    generated=json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
    keys.update({str(prod(map(int,pq))):pq for pq in generated.values()})
    old=SECOND["ARCHIVE"]
    for l in (old/"grading-keys.jsonl").read_text().splitlines():
        row=json.loads(l); keys[str(row["n"])]=[p["r"] for p in row["slots"]]
    comparator_archive={str(r["n"]):r for r in map(json.loads,(old/"receipts.jsonl").read_text().splitlines())}
    output=[]
    residues=Counter()
    cone=defaultdict(lambda:defaultdict(Fraction))
    sufficient=defaultdict(Counter)
    diag_positives=[]
    with TemporaryDirectory() as scratch:
        worker=Path(scratch)/"worker"
        SECOND["build_worker"](HERE/"cm-five-dual-lucas.c",worker)
        for i,(src,dst) in enumerate(zip(original,second,strict=True)):
            cgroup=dst["family"];n=int(dst["n"]);label=dst["label"]
            small=cgroup in ("small","sanity")
            grade_quartic=small or i in (49,50,51,52)
            if small:
                pq=[int(p) for p,e in fmpz(n).factor()]
            elif cgroup=="hard":
                pq=[]
            else:
                pq=list(map(int,keys[str(n)]))
            assert not pq or (len(pq)==2 and prod(pq)==n)
            if cgroup=="structured":
                archived=comparator_archive[str(n)]["jacobi"]
                for name in ("x","draws","t","V","gcd"):
                    assert archived[name]==dst["jacobi_negative_torus"][name],(label,name)
                residues["exact_archived_torus_controls"]+=1
            cmp=dst["jacobi_negative_torus"]; cg=int(cmp["gcd"])
            assert n%cg==0
            if "V" in cmp:
                assert gcd(int(cmp["V"]),n)==cg
            scored=[]
            for entry in dst["dual"]:
                c=entry["c"]
                den=c**4-20*c*c-80
                assert int(entry["setup_gcd"])==gcd(n,den)
                if gcd(n,den)!=1:
                    scored.append(dict(c=c,setup_gcd=str(gcd(n,den))))
                    continue
                values=[norm_test(entry[k],n) for k in ("smooth","lifted")]
                for j,k in enumerate(("smooth","lifted")):
                    assert gcd(values[j],n)==int(entry[k+"_gcd"])
                if grade_quartic:
                    orig=src["traces"]["1"]
                    base256=[20*int(orig[k][str(c)][1])**2%n for k in ("smooth","lifted")]
                    first,_=SECOND["quadratic"](worker,n,initial,tuple(map(int,entry["initial"])))
                    second256,_=SECOND["quadratic"](worker,n,n**4-1,first)
                    assert [norm_test(v,n) for v in (first,second256)]==base256
                    assert direct(n,c,L)==values
                    residues["equal_B256"]+=2;residues["equal_B8192"]+=2
                    if small and any(1<gcd(v,n)<n for v in values):
                        diag_positives.append(dict(label=label,n=str(n),center=c,divisors=[str(gcd(v,n)) for v in values]))
                axis=[]
                for r in pq:
                    if r in (2,3,5):
                        continue
                    br=case_grade(n,r,c,1,L,small)
                    assert bool(br)
                    for j,k in enumerate(("smooth","lifted")):
                        assert any(v[k+"_identity"] for v in br)==(int(entry[k+"_gcd"])%r==0)
                    axis.append(dict(r=str(r),branches=br))
                scored.append(dict(c=c,axes=axis))
            model=[]
            for name,e in (("smooth",L),("lifted",L*(n**4-1))):
                per_input=Fraction(0)
                for r in pq:
                    if r in (2,3,5):
                        per_input+=1
                        continue
                    br=branches(r,1)
                    ceiling=(sum(2*gcd(M,e) for _,M in br) if len(br)==2 else gcd(br[0][1],e))
                    per_input+=min(Fraction(1),Fraction(ceiling,r))
                    by_dual=any(e%M==0 for _,M in br)
                    by_conjugacy=False
                    if chi(5,r)==-1:
                        M=r*r-chi(-5,r)
                        residual=M//gcd(M,e)
                        by_conjugacy=(r-1)%residual==0 or (r+1)%residual==0
                    forced=by_dual or by_conjugacy
                    if forced:
                        sufficient[cgroup][name+"_forced_axes"]+=1
                        assert all(int(w[name+"_gcd"])%r==0 for w in dst["dual"] if name in w)
                    model.append(dict(r=str(r),clock=name,all_centers_by_dual=by_dual,
                                      all_centers_by_frobenius=by_conjugacy))
                cone[cgroup][name]+=min(Fraction(1),per_input)
            output.append(dict(label=label,family=cgroup,n=str(n),centers=scored,models=model))
    print(json.dumps(dict(primary_sha256=args.original_hash,repeat_sha256=args.second_hash,
           exact_residue_checks=residues,first_positive_both_forms=diag_positives[0] if diag_positives else None,
           small_rows_with_positive_exact_diagonal=len({v["label"] for v in diag_positives}),
           forced_axis_counts=sufficient,native_uniform_center_upper_sums={k:{h:float(v) for h,v in w.items()} for k,w in cone.items() if k!='hard'},rows=output),indent=2))


if __name__=="__main__":
    main()

