"""A bilinear Kummer section on two independently generated torsor curves."""
from hashlib import shake_256
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import sys
from time import process_time

from flint import fmpz, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
MENU = run_path(str(HERE / "torsor-affine-center-menu.py"))
JUMP, WALK, M = MENU["JUMP"], MENU["WALK"], MENU["M"]
WIDTH = 128


def retry_unit(n, domain, arm, index, character=None):
    width = (n.bit_length()+7)//8+8
    cap = 256**width
    setup = set()
    trial = 0
    while True:
        key = f"torsor-bilinear-v1/{domain}/{n}/{arm}/{index}/{trial}".encode()
        value = int.from_bytes(shake_256(key).digest(width), "big")
        trial += 1
        if value >= cap-cap%n:
            continue
        value %= n
        g = gcd(value, n)
        if 1 < g < n:
            setup.add(g)
        if g == 1 and (character is None or fmpz(value).jacobi(n)==character):
            return value, sorted(setup)


def trajectory(n, seed):
    b, d, x, y, guards = WALK["program"](n,seed)
    c = (d-b*x*x-y*y+x*x*y*y)*pow(x*y,-1,n)%n
    A,C = JUMP["jacobian_curve"](n,1,b,c,d)
    rec = {"seed":seed,"b":str(b),"setup":guards,"chart_events":[],"live":0}
    xs = [None]*WIDTH
    g = gcd(A*A-4*C,n)
    if g != 1:
        rec["chart_events"].append(["singular",None,str(g)])
        return b,xs,rec
    X,Y = JUMP["phi"]((x,y),1,b,c,n)
    modulus = fmpz(n)
    at,_ = JUMP["multiplier"](modulus,fmpz(A),fmpz(C),fmpz(X),fmpz(Y))
    u,v,w = (int(z) for z in at(M))
    for name, val in (("clock_infinity",w),("clock_zero",u)):
        g = gcd(val,n)
        if g != 1:
            rec["chart_events"].append([name,None,str(g)])
    if rec["chart_events"]:
        return b,xs,rec
    t=pow(w,-1,n)
    u,v=u*t*t%n,v*t*t*t%n
    at,_=JUMP["multiplier"](modulus,fmpz(A),fmpz(C),fmpz(u),fmpz(v))
    # Batch affine conversion for exactly the globally live finite, nonzero x slots.
    denominators=[]
    product=1
    for j in range(WIDTH):
        xx,_,zz=at(2*j+1)
        xx,zz=int(xx),int(zz)
        gx,gz=gcd(n,xx),gcd(n,zz)
        if gz!=1 or gx!=1:
            if gz!=1:rec["chart_events"].append(["odd_infinity",j,str(gz)])
            if gx!=1:rec["chart_events"].append(["odd_zero",j,str(gx)])
            continue
        denominators.append((j,xx,zz,product))
        product=product*zz%n
    inv=pow(product,-1,n)
    for j,xx,zz,prefix in reversed(denominators):
        w_inv=inv*prefix%n
        xs[j]=xx*w_inv*w_inv%n
        inv=inv*zz%n
    rec["live"]=len(denominators)
    return b,xs,rec


def square_table(n,seed,b,xs):
    out=[None]*len(xs)
    guards=set()
    for j,X in enumerate(xs):
        if X is not None:
            h,incidental=retry_unit(n,"square",seed,j)
            out[j]=b*h*h%n
            guards.update(incidental)
    return out,sorted(guards)


def root_product(ctx,roots):
    level=[ctx([-x,1]) for x in sorted(set(roots))]
    while len(level)>1:
        level=[level[i]*level[i+1] if i+1<len(level) else level[i]
               for i in range(0,len(level),2)]
    return level[0]


def first_hit(n, vals):
    for j,k,difference in vals:
        g=gcd(n,difference)
        if 1<g<n:
            return [j,k,str(g)]
        assert g!=n, "unit squareclasses exclude a common equality"
    return None


def compare(n,L,R,scales):
    left=[(j,x) for j,x in enumerate(L) if x is not None]
    right=[(k,x) for k,x in enumerate(R) if x is not None]
    out=[]
    poly=root_product(fmpz_mod_poly_ctx(n),[x for _,x in left]) if left and right else None
    for lam in scales:
        rr=[(k,lam*x%n) for k,x in right]
        diag=first_hit(n,((k,k,L[k]-y) for k,y in rr if L[k] is not None))
        cross=None
        if poly is not None:
            ys=sorted({y for _,y in rr})
            vals=dict(zip(ys,poly.multipoint_evaluate(ys)))
            for k,y in rr:
                if gcd(n,int(vals[y])) != 1:
                    cross=first_hit(n,((j,k,x-y) for j,x in left))
                    assert cross
                    break
        out.append({"aligned":diag,"rectangle":cross})
    return {"left":len(left),"right":len(right),
            "aligned_per_scale":sum(L[k] is not None for k,_ in right),
            "rectangle_per_scale":len(left)*len(right),"scales":out}


def solve(n):
    tic=process_time()
    scales,control_guards=[],set()
    for k in range(4):
        lam,guards=retry_unit(n,"lambda",k,0,character=-1)
        scales.append(lam)
        control_guards.update(guards)
    banks=[trajectory(n,s) for s in range(4)]
    t1=process_time()
    native=[compare(n,banks[a][1],banks[a+1][1],scales) for a in (0,2)]
    t2=process_time()
    control=[]
    for seed,(b,xs,_) in enumerate(banks):
        tab,guards=square_table(n,seed,b,xs)
        control.append(tab)
        control_guards.update(guards)
    public=[compare(n,control[a],control[a+1],scales) for a in (0,2)]
    return {"n":str(n),"curves":[c for _,_,c in banks],"lambda":list(map(str,scales)),
            "native":native,"square":public,"public_guards":sorted(control_guards),
            "cpu":{"trajectory_and_scales":t1-tic,"native_compare":t2-t1,
                   "square_generate_and_compare":process_time()-t2}}


if __name__=="__main__":
    print(json.dumps(solve(int(sys.argv[1])),separators=(",",":")))
