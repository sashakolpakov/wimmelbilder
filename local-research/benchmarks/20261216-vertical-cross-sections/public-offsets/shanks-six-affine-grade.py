"""Independent prime-axis grade and subtraction of earlier, lower-dimensional successes."""
from collections import Counter,defaultdict
from hashlib import sha256
from math import gcd,prod
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
NAME="shanks-six-affine"
REF=run_path(str(HERE/"shanks-paired-torsion.py"))
GEN=run_path(str(HERE/"shanks-paired-projective.py"))


def read(filename):
    return [json.loads(v) for v in (HERE/filename).read_bytes().splitlines()]


def nontrivial(n,vals):
    return any(1<int(v)<n for v in vals)


def grader(row,r):
    n=int(row["n"]); ring=fmpz_mod_poly_ctx(r); x=ring.gen()
    t=REF["draw"](n,"curve")%r
    f=x**3-t*x*x-(t+3)*x-1
    if not row["records"]:return dict(checks=0,hits=[])
    deg=(pow(x,r,f)-x).gcd(f).degree()
    assert deg in (0,3)
    h=r**(1 if deg else 3)-1
    sigma=-(1+pow(x,h-1,f))%f
    def conj(v):
        return (int(v[0])+int(v[1])*sigma+int(v[2])*(sigma*sigma%f))%f
    base={}
    for i in sorted({u[1] for u in row["records"]}):
        c=REF["draw"](n,f"origin-{i}")%r
        u=(c+x)*pow(c-x,h-1,f)%f
        v=(c*c+x*x)*pow(c*c-x*x,h-1,f)%f
        assert (2*u*v-u*u-1)%f==ring.zero()
        base[i]=u,v
    hits=[]
    for j in (1,2):
        e=pow(n,j,h)
        til={i:(pow(u,e,f),pow(v,e,f)) for i,(u,v) in base.items()}
        for lv,i,mode,res,co in row["records"]:
            if lv!=j:continue
            u,v=til[i]
            if mode=="rotate":v=conj(v)
            if mode=="swap":v=til[1-i][1]
            a=2*u*v%f;b=(u*u+1)%f
            A=[int(a[k]) for k in range(3)];B=[int(b[k]) for k in range(3)]
            det=(B[1]*A[2]-B[2]*A[1])%r
            assert det==int(res)%r
            aligned=all((A[k]*B[l]-B[k]*A[l])%r==0 for k,l in [(0,1),(0,2),(1,2)])
            flags=[det==0,A[1:]==[0,0],B[1:]==[0,0],aligned]
            assert flags==[int(z)%r==0 for z in co]
            if flags[0]:
                lin=None
                if not any(flags[1:]):
                    k=1 if B[1] else 2
                    slope=A[k]*pow(B[k],-1,r)%r;intercept=(A[0]-slope*B[0])%r
                    assert (a-slope*b-intercept)%f==ring.zero() and slope*intercept%r
                    lin=[str(slope),str(intercept)]
                hits.append(dict(j=j,i=i,mode=mode,line=lin,
                             A=A if lin else None,B=B if lin else None))
    return dict(checks=len(row["records"]),r=str(r),ext=1 if deg else 3,hits=hits)


def main():
    raw=HERE/f"{NAME}-rows.jsonl"
    source=read(raw.name)
    expected=json.loads((HERE/"shanks-paired-projective-freeze.json").read_bytes())["rows"]
    assert [(r["family"],r["label"],r["n"]) for r in source]==[tuple(v) for v in expected]
    projf="shanks-paired-projective-rows.jsonl";fixf="shanks-paired-fixedpoints-rows.jsonl"
    assert sha256((HERE/projf).read_bytes()).hexdigest()=="76772a0f867aebd18520f867f3e9d3e341154b7bc6092b0a536603186d602402"
    assert sha256((HERE/fixf).read_bytes()).hexdigest()=="71b6b138d35d760e2b510ff3ecbf05a704ce45d0468000b3c8e9614301f12372"
    proj,fix=read(projf),read(fixf)
    keys=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_bytes())
    for pp in json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_bytes()).values():
        keys[str(prod(map(int,pp)))]=pp
    counts=defaultdict(Counter); result=[]
    for x,y,z in zip(source,proj,fix,strict=True):
        k=x["family"];label=x["label"];nn=x["n"];n=int(nn)
        assert (k,label,nn)==(y["family"],y["label"],y["n"])==(z["family"],z["label"],z["n"])
        c=counts[k];c["n"]+=1;c["cpu"]+=x["cpu"]
        lower=bool(z["hits"]) or any(nontrivial(n,ex) or nontrivial(n,[bc]) or px and nontrivial(n,px)
                             for j,i,mo,ex,bc,px in y["tests"])
        setup=any(nontrivial(n,v if isinstance(v,list) else [v]) for v in x["guards"].values())
        flags=set(); degen=False
        for j,i,mo,res,info in x["records"]:
            assert gcd(int(res),n)==int(info[0])
            assert all(n%int(fa)==0 for fa in info)
            if nontrivial(n,info[:1]): flags.add(mo)
            if nontrivial(n,info[1:]): degen=True
        for mo in flags:c[mo]+=1
        c["setup"]+=int(setup);c["degeneracy_split_inputs"]+=int(degen)
        if k.startswith("bits-"):
            b=int(k.split("-")[1]);pq=[GEN["prime"](b,i,int(label)) for i in range(2)]
        elif k=="exhaustive":pq=list(map(int,label.split("x")))
        elif k=="hard":pq=[]
        else:pq=list(map(int,keys[nn]))
        if pq: assert len(pq)==2 and prod(pq)==n
        axes=[grader(x,r) for r in pq]
        c["native_checks"]+=sum(a["checks"] for a in axes)
        true=False
        for a in axes:
            for v in a["hits"]:
                if v["mode"]!="linked" or not v["line"]:continue
                j,i=v["j"],v["i"]
                target=next(rr for rr in x["records"] if rr[:3]==[j,i,"linked"])
                if nontrivial(n,target[-1][:1]):true=True
        c["linked_nondegenerate"]+=int(true)
        unique=("linked" in flags and true and not setup and not degen and not lower and
                not flags.intersection({"rotate","swap"}))
        c["unique_before_adjacent"]+=int(unique)
        if unique:
            # The extra lower clocks n+2,n²+2 are given the benefit of another full run.
            old=REF["solve"](n)
            unique=not any(nontrivial(n,rr[-2:]) for rr in old["tests"])
        if unique: c["unique_after_adjacent"]+=1
        if flags or unique:
            result.append(dict(n=nn,family=k,label=label,flags=sorted(flags),unique=unique,axes=axes))
    print(json.dumps(dict(rows=len(source),raw_sha256=sha256(raw.read_bytes()).hexdigest(),
                         scores=counts,hit_inputs=result),indent=2))


if __name__=="__main__":
    main()

