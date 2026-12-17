"""Modulus-only two-algebra, four-seed fixed five-isogeny section."""

from argparse import ArgumentParser
from hashlib import shake_256, sha256
from math import gcd, lcm
from pathlib import Path
from time import process_time
import json

from flint import fmpz

HERE = Path(__file__).resolve().parent
ONE = (fmpz(1),fmpz(0))
SMOOTH = lcm(*range(1,257))


class Quadratic:
    def __init__(self,n,d):
        self.n=fmpz(n)
        self.d=d

    def add(self,x,y):
        return ((x[0]+y[0])%self.n,(x[1]+y[1])%self.n)

    def sub(self,x,y):
        return ((x[0]-y[0])%self.n,(x[1]-y[1])%self.n)

    def mul(self,x,y):
        ac=x[0]*y[0]
        bd=x[1]*y[1]
        cross=(x[0]+x[1])*(y[0]+y[1])-ac-bd
        return ((ac-self.d*bd)%self.n,cross%self.n)

    def square(self,x):
        return ((x[0]*x[0]-self.d*x[1]*x[1])%self.n,(2*x[0]*x[1])%self.n)

    def norm(self,x):
        return (x[0]*x[0]+self.d*x[1]*x[1])%self.n

    def inverse(self,x):
        u=pow(self.norm(x),-1,self.n)
        return (u*x[0]%self.n,-u*x[1]%self.n)

    def double(self,P):
        a,b=self.square(P[0]),self.square(P[1])
        xx=self.square(self.add(a,b))
        z=self.mul(self.mul(P[0],P[1]),self.sub(a,b))
        return xx,(4*z[0]%self.n,4*z[1]%self.n)

    def adjacent(self,P,Q,x):
        a=self.add(self.mul(P[0],Q[0]),self.mul(P[1],Q[1]))
        b=self.sub(self.mul(P[0],Q[1]),self.mul(P[1],Q[0]))
        return self.square(a),self.mul(x,self.square(b))

    def times(self,k,x):
        P=(x,ONE)
        Q=self.double(P)
        for b in bin(k)[3:]:
            V=self.adjacent(P,Q,x)
            if b=='0':
                P,Q=self.double(P),V
            else:
                P,Q=V,self.double(Q)
        return P

    def projective(self,P):
        x,z=P
        g=gcd(int(self.n),int(self.norm(x)),int(self.norm(z)),int(self.norm(self.add(x,z))))
        return dict(X=list(map(str,x)),Z=list(map(str,z)),invalid_some=str(g),
                    infinity_some=str(gcd(int(self.n),int(self.norm(z)))),
                    infinity_all=str(gcd(int(self.n),int(z[0]),int(z[1]))))


def probe(A,x,k):
    n=int(A.n)
    D=A.sub(A.mul(A.square(x),x),x)
    gd=gcd(n,int(A.norm(D)))
    rec=dict(discriminant_norm_gcd=str(gd))
    if gd!=1:
        return rec
    Q=A.times(k,x)
    mark=rec["Q"]=A.projective(Q)
    if int(mark["invalid_some"])!=1 or int(mark["infinity_some"])!=1:
        return rec
    xq=A.mul(Q[0],A.inverse(Q[1]))
    g=gcd(n,int(A.norm(xq)))
    rec["restart_x_gcd"]=str(g)
    if g!=1:
        return rec
    Q2=A.double((xq,ONE))
    m2=rec["Q2"]=A.projective(Q2)
    Q5=A.times(5,xq)
    m5=rec["Q5"]=A.projective(Q5)
    if int(m2["invalid_some"])!=1 or int(m2["infinity_some"])!=1 or int(m5["invalid_some"])!=1:
        return rec
    x2=A.mul(Q2[0],A.inverse(Q2[1]))
    s,p=A.add(xq,x2),A.mul(xq,x2)
    gs=gcd(n,int(s[1]),int(p[1]))
    rec.update(S=list(map(str,s)),P=list(map(str,p)),scalar_coefficients_gcd=str(gs))
    if int(m5["infinity_all"])==n:
        # Q and 2Q are finite on every component; their x are distinct on exact 5-torsion.
        assert gcd(n,int(A.norm(A.sub(xq,x2))))==1 and gcd(n,int(A.norm(Q5[0])))==1
        rec["all_order_5"]=True
        rec["trace_and_scalar_product_gcd"]=str(gcd(n,int(s[0]),int(s[1]),int(p[1])))
        if gs==n:
            rec["stable_real_sum_gcd"]=str(gcd(n,int(s[0])))
    return rec


def main():
    ap=ArgumentParser()
    ap.add_argument("cohort",choices=["hard","solved","matched","small","sanity"])
    args=ap.parse_args()
    # Read only the public label and modulus from the earlier frozen 133-row panel.
    old=(HERE/"cm-line-section-blind.jsonl").read_bytes()
    assert sha256(old).hexdigest()=="965a12ba3f10fef32a746849036a9c0ebae1709931fc0eded027c9cb565443b1"
    public=[(r["label"],int(r["n"])) for r in map(json.loads,old.splitlines()) if r["cohort"]==args.cohort]
    assert len(public)==({"hard":28,"solved":28,"matched":28,"small":48,"sanity":1}[args.cohort])
    for label,n in public:
        yes=n%4==3 and n%5 in (2,3)
        row=dict(label=label,cohort=args.cohort,n=str(n),eligible=yes,trials=[])
        if yes:
            k=(n**4-1)*SMOOTH
            while k%5==0:
                k//=5
            for j in range(4):
                x=tuple(fmpz(int.from_bytes(shake_256(f"cm-five-quadratic-section/v1/{n}/{j}/{a}".encode()).digest((n.bit_length()+31)//8),"big")%n) for a in range(2))
                h=dict(seed=j,x=list(map(str,x)))
                for d in (5,1):
                    start=process_time()
                    rec=probe(Quadratic(n,d),x,k)
                    rec["cpu_seconds"]=process_time()-start
                    h[f"minus_{d}"]=rec
                row["trials"].append(h)
        print(json.dumps(row,separators=(",",":")),flush=True)


if __name__=="__main__":
    main()

