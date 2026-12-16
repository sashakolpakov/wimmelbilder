"""Independent homogeneous branch grade, reading factors only after both solver seals."""
from collections import Counter,defaultdict
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz_mod_poly_ctx


BASE=Path(__file__).resolve().parent
PRIMARY=run_path(str(BASE/"shanks-paired-torsion.py"))
REPEAT=run_path(str(BASE/"shanks-paired-projective.py"))
SHA1="73b922462a3928d695f12f2786c6b4c1bdf09f858f266884a5907c8515d34027"
SHA2="76772a0f867aebd18520f867f3e9d3e341154b7bc6092b0a536603186d602402"


def read(stem, digest):
    path=BASE/f"{stem}-rows.jsonl"
    raw=path.read_bytes()
    if digest:
        assert sha256(raw).hexdigest()==digest
    return [json.loads(line) for line in raw.splitlines()]


def one_native(row,r,q):
    n=int(row["n"]); ctx=fmpz_mod_poly_ctx(r)
    x=ctx.gen(); t=PRIMARY["draw"](n,"curve")%r
    f=x**3-t*x*x-(t+3)*x-1
    if not row["tests"]:
        return dict(r=str(r),empty=True)
    s=(t+2)+t*x-x*x; s2=s*s%f
    def cyc(w):
        return (int(w[0])+int(w[1])*s+int(w[2])*s2)%f
    deg=(pow(x,r,f)-x).gcd(f).degree()
    assert deg in (0,3)
    ext=3 if not deg else 1
    orbit_order=r**ext-1
    out=[]; checks=0
    for level in (1,2):
        # Applying true Frobenius r^level to all coefficients preserves their gcd degree.
        h=pow(q,level,orbit_order)
        forced=h in {pow(r,k,orbit_order) for k in range(ext)}
        pwr={}
        for i in sorted({w[1] for w in row["tests"]}):
            c=PRIMARY["draw"](n,f"origin-{i}")%r
            a=pow(c+x,h,f); b=pow(c-x,h,f); v=pow(c*c+x*x,h,f)
            pwr[i]=(a,b,v)
        for j,i,m,exact,guard,proj in row["tests"]:
            if j!=level: continue
            a,b,v=pwr[i]; ab=a*b%f
            if m=="swap":
                aa,bb,v=pwr[1-i]
                d=aa*bb%f
            else:
                d=ab
                if m=="rotate":
                    d=cyc(d);v=cyc(v)
            A=2*ab*v%f;B=(a*a+b*b)*d%f
            d0=(A-B).gcd(f).degree()
            assert (int(exact[0])%r==0)==(d0>0)
            assert (int(exact[1])%r==0)==(d0==3)
            bad=(a*a+b*b).gcd(f).degree()
            assert (int(guard)%r==0)==(bad>0)
            d1=None
            if proj is not None:
                d1=(A*cyc(B)-B*cyc(A)).gcd(f).degree()
                assert (int(proj[0])%r==0)==(d1>0) and (int(proj[1])%r==0)==(d1==3)
            if m=="linked" and forced:
                assert d0==3 and (d1 is None or d1==3)
            if d0 or d1:
                out.append([j,i,m,int(d0),None if d1 is None else int(d1),forced])
            checks+=1
    return dict(r=str(r),degree=ext,checks=checks,hits=out)


def scored(vals,n):
    return vals and any(1<int(v)<n for v in vals)


def main():
    rows=read("shanks-paired-projective",SHA2);old=read("shanks-paired-torsion",SHA1)
    old={r["n"]:r for r in old}
    keys=json.loads((BASE/"bielliptic-horizontal-grading-keys.json").read_bytes())
    matched=json.loads((BASE/"six-isogeny-neighbor-generated-keys.json").read_bytes())
    keys.update({str(prod(map(int,pq))):pq for pq in matched.values()})
    raw=read("shanks-paired-fixedpoints",None)
    assert len(raw)==len(rows)
    data=[];tab=defaultdict(Counter)
    for row,control in zip(rows,raw,strict=True):
        family,label,nn=row["family"],row["label"],row["n"]
        assert (family,label,nn)==(control["family"],control["label"],control["n"])
        n=int(nn)
        if family.startswith("bits-"):
            b=int(family.split("-")[1]); pq=[REPEAT["prime"](b,0,int(label)),REPEAT["prime"](b,1,int(label))]
        elif family=="exhaustive": pq=list(map(int,label.split("x")))
        elif family=="hard": pq=[]
        else: pq=list(map(int,keys[nn]))
        assert not pq or (len(pq)==2 and pq[0]*pq[1]==n)
        stats=tab[family];stats["inputs"]+=1
        stats["checks_fixedpoints"]+=control["tests"]
        fixed=bool(control["hits"]);stats["fixedpoint_split_inputs"]+=int(fixed)
        setup=any(1<int(v)<n for vs in row["guards"].values()
                  for v in (vs if isinstance(vs,list) else [vs]))
        stats["setup_split_inputs"]+=int(setup)
        names=set()
        for j,i,m,exact,g,proj in row["tests"]:
            for vals in [exact,proj]:
                if vals:
                    assert n%int(vals[0])==0 and int(vals[0])%int(vals[1])==0
            if 1<int(g)<n: names.add("denominator")
            if scored(exact,n):names.add("exact_"+m)
            if scored(proj,n):names.add("proj_"+m)
        for v in names:stats[v]+=1
        if nn in old:
            compare={(j,i,m):[g,h] for j,d,i,m,g,h in old[nn]["tests"] if d==0}
            for j,i,m,v,g,w in row["tests"]:
                assert compare[j,i,m]==v
                stats["literal_overlap"]+=1
        axes=[]
        for r in pq:
            ax=one_native(row,r,n//r)
            stats["native_checks"]+=ax.get("checks",0)
            axes.append(ax)
        linked=[]
        for prefix,pos in (("exact",3),("proj",4)):
            if prefix+"_linked" not in names:continue
            any_forced=False; any_partial=False
            for ax in axes:
                for j,i,m,v,w,forced in ax.get("hits",[]):
                    z=v if pos==3 else w
                    if m=="linked" and z:
                        any_forced |= forced
                        any_partial |= z<3
            stats[prefix+"_split_with_forced_hit"]+=int(any_forced)
            stats[prefix+"_split_with_partial_hit"]+=int(any_partial)
            if not fixed:stats[prefix+"_exceeds_single_fibre"]+=1
            if not fixed and not setup and not names & {"denominator",prefix+"_rotate",prefix+"_swap"}:
                stats[prefix+"_alone_vs_all"]+=1
                linked.append(prefix)
        data.append(dict(n=nn,family=family,label=label,axes=axes,unique=linked,
                         fixed_hits=len(control["hits"])))
    print(json.dumps(dict(primary_sha256=SHA1,repeat_sha256=SHA2,
        fixed_sha256=sha256((BASE/"shanks-paired-fixedpoints-rows.jsonl").read_bytes()).hexdigest(),
        counts=tab,rows=data),indent=2))


if __name__=="__main__":
    main()

