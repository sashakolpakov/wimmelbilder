"""Modulus-only first-arm acquisition and Velu quotient-j comparison for nine CM charts."""

from hashlib import sha256, shake_256
from math import gcd, lcm
from pathlib import Path
from time import process_time
import json

from flint import fmpz

HERE = Path(__file__).resolve().parent
# Keep the Gaussian chart first for comparison to the single-field run.
MODELS = ((-4,1728),(-3,0),(-7,-3375),(-8,8000),(-11,-32768),(-19,-884736),
          (-43,-884736000),(-67,-147197952000),(-163,-262537412640768000))
ARMS = (5,13,17,29,37,41,53,61,73,89,97)


def eligible(n):
    for disc,j in MODELS:
        if fmpz(disc).jacobi(n) != -1:
            continue
        for ell in ARMS:
            if pow(disc,(ell-1)//2,ell)==1 and pow(n,(ell-1)//2,ell)==ell-1:
                yield disc,j,ell


def model(j,n):
    if j==1728:
        return fmpz(-1),fmpz(0)
    if j==0:
        return fmpz(0),fmpz(1)
    return fmpz(3*j*(1728-j)%n),fmpz(2*j*(1728-j)**2%n)


def xmul(k,x0,a,b,n):
    # Differential Kummer ladder on y^2=x^3+ax+b.
    x0=fmpz(x0)
    def twice(P):
        x,z=P
        xx,zz=x*x%n,z*z%n
        az,bz=a*zz%n,b*zz*z%n
        return ((xx-az)**2-8*x*bz)%n,4*z*(x*(xx+az)+bz)%n
    def add(P,Q):
        x,z=P
        y,w=Q
        zw,xw,yz=z*w%n,x*w%n,y*z%n
        return ((x*y-a*zw)**2-4*b*zw*(xw+yz))%n,x0*(xw-yz)**2%n
    left=(x0,fmpz(1))
    right=twice(left)
    for bit in bin(k)[3:]:
        mid=add(left,right)
        if bit=="0":
            left,right=twice(left),mid
        else:
            left,right=mid,twice(right)
    return left


def trial(n,j,ell,a,b,x,e):
    out={}
    def affine(P,stage):
        X,Z=P
        g=gcd(Z,n)
        out[stage]=str(g)
        if g==1:
            return int(X)*pow(int(Z),-1,n)%n
        return None
    guard=gcd(int(x*(x**3+a*x+b)),n)
    if guard!=1:
        return dict(start_guard=str(guard))
    out["start_x"]=str(x)
    y=affine(xmul(e,x,a,b,n),"prepared_infinity")
    if y is None:
        return out
    two=gcd(int(y*(y**3+a*y+b)),n)
    if two!=1:
        out["prepared_chart"]=str(two)
        return out
    lt=xmul(ell,y,a,b,n)
    primitive=gcd(gcd(lt[0],lt[1]),n)
    if primitive!=1:
        out["invalid_projective"]=str(primitive)
        return out
    out["ell_infinity"]=str(gcd(lt[1],n))
    if int(out["ell_infinity"])!=n:
        return out
    roots=[]
    for i in range(1,(ell+1)//2):
        root=affine(xmul(i,y,a,b,n),f"kernel_chart_{i}")
        if root is None:
            return out
        roots.append(root)
    t=2*sum(3*z*z+a for z in roots)
    w=2*sum(5*z**3+3*a*z+2*b for z in roots)
    anew,bnew=(a-5*t)%n,(b-7*w)%n
    num=4*anew**3%n
    den=(num+27*bnew*bnew)%n
    out["quotient_chart"]=str(gcd(den,n))
    out["j_difference"]=str(gcd(1728*num-j*den,n))
    out["kernel_abscissas"]=[str(z) for z in roots]
    return out


def run_one(n,label,cohort):
    t0=process_time()
    options=list(eligible(n))
    row=dict(label=label,cohort=cohort,n=str(n),public_pairs=len(options),trials=[])
    if not options:
        return row
    disc,j,ell=options[0]
    row.update(D=disc,j=j,ell=ell)
    a,b=model(j,n)
    guard=gcd(int(4*a**3+27*b*b),n)
    row["model_guard"]=str(guard)
    if guard!=1:
        return row
    e=(n*n-1)*lcm(*range(1,257))
    while e%ell==0:
        e//=ell
    for i in range(4):
        data=shake_256(f"cm-velu-line-v1/{n}/{i}".encode()).digest((n.bit_length()+31)//8)
        x=1+int.from_bytes(data,"big")%(n-1)
        row["trials"].append(trial(n,j,ell,a,b,x,e))
    row["cpu"]=process_time()-t0
    return row


def main():
    panel=json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    cases=[(int(r["n"]),r["label"],r["cohort"]) for r in panel if r["cohort"] in ("hard","solved")]
    generated=json.loads((HERE/"six-isogeny-neighbor-inputs.json").read_text())
    cases.extend((int(r["n"]),r["label"],"matched") for r in generated if r["cohort"]=="matched")
    cases.extend((int(n),f"small-{i}","small") for i,n in enumerate(json.loads((HERE/"cm-line-small-moduli.json").read_text())))
    cases.append((247,"247","sanity"))
    dest=HERE/"cm-velu-line-blind.jsonl"
    with dest.open("w") as f:
        for n,label,cohort in cases:
            print(json.dumps(run_one(n,label,cohort),separators=(",",":")),file=f,flush=True)
    print(sha256(dest.read_bytes()).hexdigest())
if __name__=="__main__":
    main()

