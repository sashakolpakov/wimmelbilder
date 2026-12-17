"""Native signed affine verification after the independent-curve campaign sealed."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from flint import fmpz

HERE = Path(__file__).resolve().parent
BASE=run_path(str(HERE/"torsor-tensor-bilinear.py"))
W=BASE["WALK"]
M=BASE["M"]
RAW=HERE/"torsor-tensor-bilinear-rows.jsonl"
DIGEST="9087ea2c33b2cbdf7ea36b44f4b431fd02149b20d39582228c3ea6e6babad3fe"


def add(P,Q,A,C,r):
    if P is None: return Q
    if Q is None: return P
    x,y=P
    z,v=Q
    if x==z:
        if not (y+v)%r: return None
        slope=(3*x*x+2*A*x+C)*pow(2*y,-1,r)%r
    else:
        slope=(v-y)*pow(z-x,-1,r)%r
    u=(slope*slope-A-x-z)%r
    return u, (slope*(x-u)-y)%r


def mul(P,k,A,C,r):
    out=None
    for bit in bin(k)[2:]:
        out=add(out,out,A,C,r)
        if bit=="1":out=add(out,P,A,C,r)
    return out


def chi(a,r):
    return fmpz(a).jacobi(fmpz(r))


def line(r,A,C,X,Y):
    r=fmpz(r)
    A,C,X,Y=(fmpz(z)%r for z in (A,C,X,Y))
    assert (Y*Y-X*(X*X+A*X+C))%r==0
    P=mul((X,Y),M,A,C,r)
    current=P
    jump=add(P,P,A,C,r)
    out=[]
    for j in range(128):
        if current is not None:
            x,y=current
            assert (y*y-x*(x*x+A*x+C))%r==0
            if x: assert chi(x,r)==chi(X,r)
            out.append((int(x),int(y)))
        else:out.append(None)
        current=add(current,jump,A,C,r)
    return out


def model(n,seed):
    b,d,x,y,_=W["program"](n,seed)
    c=(d-b*x*x-y*y+x*x*y*y)*pow(x*y,-1,n)%n
    A,C=(c*c-4*(b+d))%n,16*b*d%n
    X,Y=4*b*x*x%n,4*b*x*(2*(1-x*x)*y+c*x)%n
    return b,x,A,C,X,Y


def global_lines(p,q,L):
    live=lambda P:P is not None and P[0]!=0
    if not all(live(a[0]) for a in L):
        return [[None]*128 for _ in L]
    return [[P[0] if all(live(S[j]) for S in L) else None for j,P in enumerate(S)] for S in L]


def witness(p,q,left,right,left_class,right_class,scale):
    primes=(p,q)
    active=[i for i,r in enumerate(primes) if chi(left_class*right_class*scale,r)==1]
    assert len(active)==1
    s=active[0]; r=primes[s]
    by_x={}
    for j,X in enumerate(left[s]):
        if X is not None: by_x.setdefault(X,j)
    same=None
    cross=None
    for k,Y in enumerate(right[s]):
        if Y is None:continue
        target=(scale*Y)%r
        if same is None and left[s][k]==target:same=[k,k,str(r)]
        if cross is None and target in by_x:cross=[by_x[target],k,str(r)]
    return {"aligned":same,"rectangle":cross}


def keys():
    solved=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_bytes())
    matched=json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_bytes())
    ordinary=json.loads((HERE/"torsor-affine-center-menu-grade.json").read_bytes())["records"]
    return ({k:list(map(int,v)) for k,v in solved.items()},
            {k:list(map(int,v)) for k,v in matched.items()},
            {r["n"]:r["verified_native_primes"] for r in ordinary})


def key(row,K):
    if row["cohort"]=="solved":return K[0][row["n"]]
    if row["cohort"]=="matched":return K[1][row["label"]]
    return K[2][row["n"]]


def grade():
    assert sha256(RAW.read_bytes()).hexdigest()==DIGEST
    K=keys()
    summary={};records=[]
    for row in map(json.loads,RAW.read_text().splitlines()):
        if row["cohort"]=="hard":continue
        n=int(row["n"]);p,q=key(row,K);assert p*q==n
        cols=[]; publics=[];classes=[];point_checks=0
        for seed in range(4):
            b,x,A,C,X,Y=model(n,seed);classes.append(b)
            if any((A*A-4*C)%r==0 for r in (p,q)):
                gl=[[None]*128,[None]*128]
            else:
                local=[line(r,A,C,X,Y) for r in (p,q)]
                gl=global_lines(p,q,local);point_checks+=256
            assert sum(v is not None for v in gl[0])==row["curves"][seed]["live"]
            cols.append(gl)
            raw,_=BASE["square_table"](n,seed,b,gl[0])
            publics.append([[None if v is None else v%r for v in raw] for r in (p,q)])
        cells=hits=0
        for name,source in (("native",cols),("square",publics)):
            for pair,(l,r) in enumerate(((0,1),(2,3))):
                checks=row[name][pair]["scales"]
                for s,lam in enumerate(map(int,row["lambda"])):
                    expected=witness(p,q,source[l],source[r],classes[l],classes[r],lam)
                    assert expected==checks[s], (row["label"],name,pair,s,expected,checks[s])
                    hits+=int(expected["rectangle"] is not None)
                    cells+=2
        summary.setdefault(row["cohort"],Counter()).update(inputs=1,native_signed_points=point_checks,
                   section_first_decisions=cells,rectangle_witnesses=hits)
        records.append({"cohort":row["cohort"],"label":row["label"],"signed_points":point_checks,
                        "section_first_decisions":cells,"rectangular_witnesses":hits})
    return {"raw_sha256":DIGEST,"summary":summary,"records":records}


if __name__=="__main__":
    print(json.dumps(grade(),indent=2))
