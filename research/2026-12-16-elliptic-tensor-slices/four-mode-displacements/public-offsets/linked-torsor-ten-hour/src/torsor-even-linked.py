"""Fold the same linked torsor/twist rectangles before and after a dyadic clock."""
from math import gcd
from pathlib import Path
from runpy import run_path
import json
import sys
from time import process_time
from flint import fmpz, fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
SELF=run_path(str(HERE/"torsor-linked-twist-self-bsgs.py"))
LINK=SELF["MODEL"]
BASE,J=LINK["BASE"],LINK["J"]
M,W=LINK["M"],128


def regular(n,points,tag,guards):
    """Only use finite points with unit abscissa and ordinate on both strategies."""
    out=[None]*len(points)
    saved=[];prod=1
    for j,(x,y,z) in enumerate(points):
        x,y,z=map(int,(x,y,z))
        gs=(gcd(z,n),gcd(x,n),gcd(y,n))
        for kind,g in zip(("infinity","zero_x","zero_y"),gs):
            if g!=1:guards.append([tag,j,kind,str(g)])
        if gs==(1,1,1):
            saved.append((j,x,y,z,prod));prod=prod*z%n
    inv=pow(prod,-1,n)
    for j,x,y,z,prefix in reversed(saved):
        w=inv*prefix%n;ww=w*w%n
        out[j]=(x*ww%n,y*ww*w%n);inv=inv*z%n
    return out


def self_compare(n,babies,giants):
    ll=[(j,P) for j,P in enumerate(babies,1) if P is not None]
    rr=[(k,P) for k,P in enumerate(giants,1) if P is not None]
    out={"tested":len(ll)*len(rr),"witness":None,"sign_split":None,"globals_before":0}
    if not ll or not rr:return out
    poly=BASE["root_product"](fmpz_mod_poly_ctx(n),[x for _,(x,y) in ll])
    xx=sorted({x for _,(x,y) in rr});values=dict(zip(xx,poly.multipoint_evaluate(xx)))
    for k,(z,v) in rr:
        if gcd(n,int(values[z]))==1:continue
        for j,(x,y) in ll:
            g=gcd(n,z-x)
            if 1<g<n:
                out["witness"]=[j,k,str(g)]
                return out
            if g==n:
                out["globals_before"]+=1
                for sign in (-1,1):
                    g=gcd(n,y-sign*v)
                    if 1<g<n and out["sign_split"] is None:
                        out["sign_split"]=[j,k,sign,str(g)]
    return out


def lane(n,A,C,P,initial):
    R=fmpz(n);A=fmpz(A);C=fmpz(C)
    at=lambda pt:J["multiplier"](R,A,C,*map(fmpz,pt))[0]
    rec={"initial_guards":[],"linked_guards":[],"self_guards":[]}
    q=regular(n,[initial],"initial",rec["initial_guards"])[0]
    null=[None]*W
    if q is None:
        rec["self"]=self_compare(n,[],[])
        return null,rec
    multiples=at(q)
    linked=regular(n,[multiples(2*j+1) for j in range(W)],"odd",rec["linked_guards"])
    d=regular(n,[multiples(2)],"2e",rec["self_guards"])[0]
    if d is None:
        rec["self"]=self_compare(n,[],[])
    else:
        db=at(d)
        babies=regular(n,[db(i) for i in range(1,W+1)],"baby",rec["self_guards"])
        g=regular(n,[db(2*W)],"stride",rec["self_guards"])[0]
        dg=at(g) if g else None
        giants=regular(n,[dg(i) for i in range(1,W+1)],"giant",rec["self_guards"]) if dg else null
        rec["self"]=self_compare(n,babies,giants)
    return [None if pt is None else pt[0] for pt in linked],rec


def solve(n):
    start=process_time()
    rows=[]
    for seed in range(4):
        setup,spec=SELF["origins"](n,seed)
        out={"seed":seed,"setup":[str(g) for g in setup if 1<g<n]}
        rows.append(out)
        if spec is None:continue
        A,C,P,lam,Q,z=spec
        out.update(lam=str(lam),z=str(z))
        R=fmpz(n);a2,c2=lam*A%n,lam**2*C%n
        led=J["multiplier"](R,fmpz(A),fmpz(C),*map(fmpz,P))[0]
        red=J["multiplier"](R,fmpz(a2),fmpz(c2),*map(fmpz,Q))[0]
        inv=pow(lam,-1,n)
        for tag,e in (("odd",M),("dyadic",M<<16)):
            lt,lr=lane(n,A,C,P,led(e))
            rt,rr=lane(n,a2,c2,Q,red(e))
            comp=BASE["compare"](n,lt,rt,[inv])
            out[tag]={"left":lr,"right":rr,"section":comp}
    return {"n":str(n),"seeds":rows,"cpu":round(process_time()-start,5)}


if __name__=="__main__":
    print(json.dumps(solve(int(sys.argv[1])),separators=(",",":")))
