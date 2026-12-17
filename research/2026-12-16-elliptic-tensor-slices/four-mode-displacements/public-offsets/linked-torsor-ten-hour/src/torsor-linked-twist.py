"""One torsor quotient and an independently sampled Kummer point on its twist."""
from hashlib import shake_256
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import sys
from time import process_time
from flint import fmpz

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "torsor-tensor-bilinear.py"))
J, W, M = BASE["JUMP"], BASE["WALK"], BASE["M"]
WIDTH, SLOPES = 128, 64


def uniform(n, seed, proposal):
    width = (n.bit_length()+7)//8 + 8
    ceiling = 256**width
    i = 0
    while True:
        key = f"torsor-linked-twist-v1/slope/{n}/{seed}/{proposal}/{i}".encode()
        value = int.from_bytes(shake_256(key).digest(width), "big")
        if value < ceiling-ceiling%n:
            return value % n
        i += 1


def live_line(n, A, C, X, Y, rescale):
    R = fmpz(n)
    at, _ = J["multiplier"](R, fmpz(A), fmpz(C), fmpz(X), fmpz(Y))
    u, v, w = at(M)
    guards = []
    for name, value in (("initial_infinity",w),("initial_zero",u)):
        g = gcd(int(value), n)
        if g != 1:
            guards.append([name,None,str(g)])
    out = [None]*WIDTH
    if guards:
        return out, guards
    inv = pow(w, -1, R)
    at, _ = J["multiplier"](R,fmpz(A),fmpz(C),u*inv**2%R,v*inv**3%R)
    product = 1
    saved = []
    for j in range(WIDTH):
        u, _, w = at(2*j+1)
        u, w = int(u), int(w)
        gx, gz = gcd(n,u), gcd(n,w)
        if gx != 1 or gz != 1:
            if gx != 1:
                guards.append(["odd_zero",j,str(gx)])
            if gz != 1:
                guards.append(["odd_infinity",j,str(gz)])
            continue
        saved.append((j,u,w,product))
        product = product*w % n
    inv = pow(product, -1, n)
    for j,u,w,prefix in reversed(saved):
        out[j] = u*(inv*prefix % n)**2*rescale % n
        inv = inv*w % n
    return out, guards


def linked(n, seed):
    b, d, x, y, setup = W["program"](n,seed)
    c = (d-b*x*x-y*y+x*x*y*y)*pow(x*y,-1,n) % n
    A,C = J["jacobian_curve"](n,1,b,c,d)
    guard = gcd(A*A-4*C,n)
    rec = {"seed":seed, "original_setup":setup, "discriminant_gcd":str(guard),
           "proposal_guards":[], "comparison_guards":[]}
    if guard != 1:
        return rec
    X,Y = J["phi"]((x,y),1,b,c,n)
    y0 = Y*pow(2*x,-1,n)%n
    assert (y0*y0-b*(X*X+A*X+C))%n == 0
    inv_b = pow(b,-1,n)
    for proposal in range(SLOPES):
        t=uniform(n,seed,proposal)
        den=(t*t-b)%n
        g=gcd(den,n)
        if g != 1:
            rec["proposal_guards"].append([proposal,"pole",str(g)])
            continue
        step=(b*(2*X+A)-2*y0*t)*pow(den,-1,n)%n
        z=(X+step)%n
        yy=(y0+t*step)%n
        zero=gcd(z*yy,n)
        if zero != 1:
            rec["proposal_guards"].append([proposal,"zero",str(gcd(z,n)),str(gcd(yy,n))])
            continue
        lam=z*inv_b%n
        if fmpz(lam).jacobi(n) != -1:
            continue
        break
    else:
        rec["attempts"] = SLOPES
        return rec
    rec.update(attempts=proposal+1, z=str(z), lam=str(lam))
    assert (z*(z*z+A*z+C)-lam*yy*yy)%n==0
    scale=pow(lam,-1,n)
    A2,C2=lam*A%n,lam**2*C%n
    qx,qy=lam*z%n,lam**2*yy%n
    assert (qy*qy-qx*(qx*qx+A2*qx+C2))%n==0
    left,lguards=live_line(n,A,C,X,Y,1)
    right,rguards=live_line(n,A2,C2,qx,qy,scale)
    rec.update(left_guards=lguards,right_guards=rguards)
    h, incidental=BASE["retry_unit"](n,"linked-twist-displaced-v1",seed,0)
    rec["comparison_guards"].extend(incidental)
    nu=pow(h,2,n)
    rec["displacement"]=str(nu)
    rec["elliptic"]=BASE["compare"](n,left,right,[1,nu])
    lp,rp = [],[]
    for col, slots, tab, cls in (("L",left,lp,b),("R",right,rp,z)):
        for j,val in enumerate(slots):
            if val is None:
                tab.append(None)
                continue
            h,incidental=BASE["retry_unit"](n,"linked-twist-unit-"+col,seed,j)
            rec["comparison_guards"].extend(incidental)
            tab.append(cls*h*h%n)
    rec["square"]=BASE["compare"](n,lp,rp,[1])
    return rec


def solve(n):
    start=process_time()
    out=[linked(n,s) for s in range(4)]
    return {"n":str(n),"seeds":out,"cpu_seconds":round(process_time()-start,5)}


if __name__=="__main__":
    print(json.dumps(solve(int(sys.argv[1])),separators=(",",":")))
