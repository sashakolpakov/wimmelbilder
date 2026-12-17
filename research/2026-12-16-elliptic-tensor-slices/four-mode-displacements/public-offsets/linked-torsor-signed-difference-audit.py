"""Check the first and last sealed composite-ring resultants by literal quadratic arithmetic."""
import hashlib
import json
import math
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
GET=run_path(str(HERE/"torsor-linked-twist-self-bsgs.py"))["origins"]
SEAL="43e3b248d7d8c22976b0b0c60591806375c8fc49b44d68370ac78926d3e1d170"


def audit(row):
    n=int(row["n"])
    setup,model=GET(n,row["seed"])
    assert not [v for v in setup if 1<v<n]
    A,C,(x,y),lam,(qx,qy),_=model
    z=qx*pow(lam,-1,n)%n
    u=qy*pow(lam,-2,n)%n
    def minus(a,b):
        return (a[0]-b[0])%n,(a[1]-b[1])%n
    def plus(a,b):
        return (a[0]+b[0])%n,(a[1]+b[1])%n
    def times(a,k):
        return a[0]*k%n,a[1]*k%n
    def mul(a,b):
        x,y=a
        s,t=b
        return (x*s+lam*y*t)%n,(x*t+y*s)%n
    def norm(a):
        x,y=a
        return (x*x-lam*y*y)%n
    def sq(a):
        return mul(a,a)
    def double(point):
        a,b=point
        ab=mul(a,b)
        a2,b2=sq(a),times(sq(b),C)
        return sq(minus(a2,b2)),times(mul(ab,plus(plus(a2,b2),times(ab,A))),4)
    def dadd(p,q,diff):
        a,b=p
        c,d=q
        x,z=diff
        return (mul(z,sq(minus(mul(a,c),times(mul(b,d),C)))),
                mul(x,sq(minus(mul(a,d),mul(b,c)))))
    def scale(point,k):
        p,q=point,double(point)
        for bit in bin(k)[3:]:
            if bit=="1":
                p,q=dadd(p,q,point),double(q)
            else:
                p,q=double(p),dadd(p,q,point)
        return p
    def affine(point):
        x,z=point
        return times(mul(x,(z[0],-z[1])),pow(norm(z),-1,n))
    def line(start,length):
        prev,cur=start,double(start)
        ans=[affine(prev),affine(cur)]
        for _ in range(2,length):
            prev,cur=cur,dadd(cur,start,prev)
            ans.append(affine(cur))
        return ans
    den=(x-z)**2%n
    assert math.gcd(den,n)==1
    initial=(((y*y+lam*u*u-(A+x+z)*den)%n,(-2*y*u)%n),(den,0))
    base=scale(initial,math.lcm(*range(1,256,2))<<16)
    w=row["width"]
    left,right=line(base,w),line(scale(base,2*w),w)
    value=1
    for x in left:
        for y in right:
            value=value*norm(minus(x,y))*norm(minus(x,(y[0],-y[1])))%n
    assert value==int(row["mixed"]["product"])
    return dict(index=row["index"],input_bits=n.bit_length(),quadratic_pairs=w*w,
                signed_differences=4*w*w,product_matches=True,verified_gcd=math.gcd(value,n))


if __name__=="__main__":
    raw=(HERE/"linked-torsor-signed-difference-matched-hard.jsonl").read_bytes()
    from runpy import run_path
    run_path(str(HERE / "matched-section-replay-hash.py"))["verify"](HERE / "linked-torsor-signed-difference-matched-hard.jsonl")
    rows=list(map(json.loads,raw.splitlines()))
    print(json.dumps(dict(original_sealed_sha256=SEAL,replay_sha256=hashlib.sha256(raw).hexdigest(),endpoints=[audit(rows[0]),audit(rows[-1])]),indent=2))
