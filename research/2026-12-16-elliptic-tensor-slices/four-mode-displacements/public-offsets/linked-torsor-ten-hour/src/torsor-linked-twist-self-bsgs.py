"""Post hoc single-point order controls for the conic-selected linked-twist experiment."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time
import json

from flint import fmpz, fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
MODEL=run_path(str(HERE/"torsor-linked-twist.py"))
RAW=HERE/"torsor-linked-twist-rows.jsonl"
W=128


def origins(n,seed):
    b,d,x,y,setup=MODEL["W"]["program"](n,seed)
    c=(d-b*x*x-y*y+x*x*y*y)*pow(x*y,-1,n)%n
    A,C=MODEL["J"]["jacobian_curve"](n,1,b,c,d)
    guard=gcd(A*A-4*C,n)
    if guard!=1:return list(setup)+[guard],None
    X,Y=MODEL["J"]["phi"]((x,y),1,b,c,n)
    y0=Y*pow(2*x,-1,n)%n
    for i in range(MODEL["SLOPES"]):
        t=MODEL["uniform"](n,seed,i)
        den=(t*t-b)%n;g=gcd(den,n)
        if g!=1:
            setup.append(g);continue
        step=(b*(2*X+A)-2*y0*t)*pow(den,-1,n)%n
        z=(X+step)%n;w=(y0+t*step)%n
        if gcd(z*w,n)!=1:
            setup.extend([gcd(z,n),gcd(w,n)]);continue
        lam=z*pow(b,-1,n)%n
        if fmpz(lam).jacobi(n)==-1:
            return setup,(A,C,(X,Y),lam,(lam*z%n,lam*lam*w%n),z)
    return setup,None


def self_bsgs(n,A,C,P):
    """Use two equal-size direct comparison tables; keep chart and global events separate."""
    start=process_time();R=fmpz(n);A,C=map(fmpz,(A,C))
    guards=[]
    def normalize(points,tag):
        out=[None]*len(points); product=1; safe=[]
        for i,(x,y,z) in enumerate(points):
            x,y,z=map(int,(x,y,z))
            ux,uz=gcd(n,x),gcd(n,z)
            for name,g in (("zero",ux),("infinity",uz)):
                if g!=1:guards.append([tag,i+1,name,str(g)])
            if ux==uz==1:
                safe.append((i,x,y,z,product));product=product*z%n
        inv=pow(product,-1,n)
        for i,x,y,z,prefix in reversed(safe):
            q=inv*prefix%n;out[i]=(x*q*q%n,y*q**3%n);inv=inv*z%n
        return out
    def at(point):
        return MODEL["J"]["multiplier"](R,A,C,*map(fmpz,point))[0]
    def finish(nb,ng,first,full,sign):
        return {"live":[nb,ng],"comparisons":nb*ng,"first_proper":first,
                "global_equal_before_hit":full,"first_sign_split":sign,
                "guards":guards,"cpu_seconds":process_time()-start}
    Q=normalize([at(P)(MODEL["M"])],"m")[0]
    if Q is None:return finish(0,0,None,0,None)
    Q=normalize([at(Q)(2)],"2m")[0]
    if Q is None:return finish(0,0,None,0,None)
    baby_at=at(Q)
    babies=normalize([baby_at(i) for i in range(1,W+1)],"baby")
    G=normalize([baby_at(2*W)],"giant_stride")[0]
    left=[(i+1,v) for i,v in enumerate(babies) if v is not None]
    if G is None:return finish(len(left),0,None,0,None)
    giant_at=at(G)
    giants=normalize([giant_at(i) for i in range(1,W+1)],"giant")
    right=[(i+1,v) for i,v in enumerate(giants) if v is not None]
    if not left or not right:return finish(len(left),len(right),None,0,None)
    root_poly=MODEL["BASE"]["root_product"](fmpz_mod_poly_ctx(n),[v[0] for _,v in left])
    ys=sorted({v[0] for _,v in right});evals=dict(zip(ys,root_poly.multipoint_evaluate(ys)))
    common=0;sign=None
    for j,(xg,yg) in right:
        if gcd(n,int(evals[xg]))==1:continue
        for i,(xb,yb) in left:
            g=gcd(xg-xb,n)
            if 1<g<n:
                assert n%g==0
                return finish(len(left),len(right),[i,j,str(g)],common,sign)
            if g==n:
                common+=1
                for s in (1,-1):
                    u=gcd(yg-s*yb,n)
                    if 1<u<n and sign is None:sign=[i,j,s,str(u)]
    return finish(len(left),len(right),None,common,sign)


def run(job):
    cohort,name,n=job
    start=process_time();rows=[]
    for seed in range(4):
        setup,cfg=origins(n,seed)
        rec={"seed":seed,"setup":[str(s) for s in setup if 1<s<n]}
        if cfg:
            A,C,P,lam,Pt,z=cfg
            rec.update(lam=str(lam),z=str(z),original=self_bsgs(n,A,C,P),
                       twist=self_bsgs(n,lam*A%n,lam*lam*C%n,Pt))
        rows.append(rec)
    return {"cohort":cohort,"label":name,"n":str(n),"seeds":rows,"cpu_seconds":process_time()-start}


def emit(r):print(json.dumps(r,separators=(",",":")),flush=True)


def main():
    original=[json.loads(s) for s in RAW.read_text().splitlines()]
    assert len(original)==180
    raw_by_n={r["n"]:r for r in original}
    jobs=sorted([(r["cohort"],r["label"],int(r["n"])) for r in original],
                key=lambda j:(not j[0].startswith("fresh"),j[0],j[1]))
    emit({"kind":"freeze","post_hoc":True,"width":W,"baby":[1,W],"giant_multipliers":[2*W*i for i in range(1,W+1)],
          "start":"2m","seeds":[0,1,2,3],"original_sha256":sha256(RAW.read_bytes()).hexdigest(),
          "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
          "origin_source_sha256":sha256((HERE/"torsor-linked-twist.py").read_bytes()).hexdigest()})
    start=monotonic()
    with ProcessPoolExecutor(max_workers=4) as pool:
        for row in pool.map(run,jobs,chunksize=1):
            old=raw_by_n[row["n"]]
            for t,s in zip(row["seeds"],old["seeds"],strict=True):
                assert (t["seed"],t.get("lam"),t.get("z"))==(s["seed"],s.get("lam"),s.get("z"))
            emit(row)
    emit({"kind":"complete","inputs":len(jobs),"wall_seconds":monotonic()-start})


if __name__=="__main__":main()
