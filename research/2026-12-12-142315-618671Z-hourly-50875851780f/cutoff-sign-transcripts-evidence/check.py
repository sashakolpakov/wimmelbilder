"""Factor-free compilation of four exact semiclassical first cutoff signs."""
from bisect import bisect_right
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt,prod
from pathlib import Path
import json

LO,HI=Q(1,2),Q(1)


def val(line,z):
    return line[0]*z+line[1]


def minus(a,b):
    return (a[0]-b[0],a[1]-b[1])


def scale(a,s):
    return a[0]*s,a[1]*s


def affine(slope,constant):
    return slope,constant


class Envelope:
    def __init__(self,n,D,ell,divs):
        k=D*ell
        ds=sorted({v for d in divs for v in (d,d*ell)})
        self.small=[b for b in ds if b*b<=k]
        self.knots=[Q(a*b,k) for a,b in zip(self.small,self.small[1:])]
        self.k=k
        pure=min(n*d+k//d for d in ds)
        bounds=sorted({LO,HI}|{v for v in self.knots if LO<v<HI})
        for v in bounds:
            assert n*val(self.line(v),v)**2<=pure*pure*v
    def line(self,v):
        b=self.small[bisect_right(self.knots,v)]
        return self.k//b,b


def compiler(n,ps,points):
    D=prod(ps)
    divs=[1]
    for p in ps:
        divs += [d*p for d in divs]
    ens=[Envelope(n,D,l,divs) for l in points]
    bounds=sorted({LO,HI}|{v for en in ens for v in en.knots if LO<v<HI})
    pieces=[]
    for l,r in zip(bounds,bounds[1:]):
        v=(l+r)/2
        lines=[en.line(v) for en in ens]
        def sec(i,j):
            slope=scale(minus(lines[j],lines[i]),Q(n,D*(points[j]-points[i])))
            const=minus(lines[i],scale(slope,Q(points[i]*D,n)))
            return slope,const
        s1,a1=sec(0,1); s2,a2=sec(2,3)
        num,den=minus(a2,a1),minus(s1,s2)
        assert min(val(den,l),val(den,r))>0
        pieces.append((l,r,num,den))
    return pieces


def T(piece,v):
    l,r,num,den=piece
    return Q(val(num,v),val(den,v))


def preimage(pieces,zlo,zhi):
    out=[]
    for piece in pieces:
        l,r,num,den=piece
        a,b=T(piece,l),T(piece,r)
        if max(a,b)<zlo or min(a,b)>zhi:
            continue
        bounds=[l,r]
        for z in (zlo,zhi):
            m,c=minus(num,scale(den,z))
            if m and l< -Q(c,m)<r:
                bounds.append(-Q(c,m))
        bounds=sorted(set(bounds))
        for left,right in zip(bounds,bounds[1:]):
            if zlo<=T(piece,(left+right)/2)<=zhi:
                out.append((left,right))
        out += [(v,v) for v in bounds if zlo<=T(piece,v)<=zhi]
    merged=[]
    for l,r in sorted(out):
        if merged and l<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(r,merged[-1][1]))
        else:
            merged.append((l,r))
    return merged


def natives(n,regions):
    found=set()
    count=0
    for l,r in regions:
        x=n*l; y=n*r
        lo=isqrt(x.numerator//x.denominator)
        lo+=lo*lo<x
        hi=isqrt(y.numerator//y.denominator)
        count+=max(0,hi-lo+1)
    if count<=100000:
        for l,r in regions:
            x=n*l;y=n*r
            lo=isqrt(x.numerator//x.denominator);lo+=lo*lo<x
            hi=isqrt(y.numerator//y.denominator)
            found.update(v for v in range(lo,hi+1) if n%v==0 and 1<v<n)
    return count,sorted(found)


def analyze(n,ps,points):
    pieces=compiler(n,ps,points)
    constant=set()
    for piece in pieces:
        l,r,*_=piece
        if T(piece,l)==T(piece,r):
            constant.add(T(piece,l))
    ext=[T(piece,x) for piece in pieces for x in piece[:2]]
    z0,z1=min(ext),max(ext)
    neg=preimage(pieces,z0,(z0+z1)/2)
    eps=Q(1,2**((n.bit_length()+1)//2))
    tests=[]
    for i in range(1,16):
        z=z0+(z1-z0)*i/16
        if any(abs(a-z)<=eps for a in constant):
            continue
        U=preimage(pieces,z-eps,z+eps)
        count,factors=natives(n,U)
        tests.append({"z":str(z),"components":len(U),"candidate_integers":count,
                      "factor_hits":factors,"log2_length_floor":size_bits(sum(r-l for l,r in U))})
    return {"linear_pieces":len(pieces),"plateau_values":len(constant),"zmin":float(z0),
            "zmax":float(z1),"area_below_mid_fraction":float(sum(r-l for l,r in neg)/(HI-LO)),
            "tests":tests},pieces


def size_bits(v):
    if not v:
        return None
    j=v.numerator.bit_length()-v.denominator.bit_length()
    return j-(Q(2)**j>v)


def main():
    data=json.loads(Path(__file__).with_name('public-input.json').read_text())
    n=data["n"]; ps=data["front_primes"]; pairs=data["prime_packet"]; D=prod(ps)
    outputs=[]
    prepared=[]
    for i,j in combinations(range(3),2):
        points=[pairs[q][p] for q in (i,j) for p in ('p','q')]
        out,pieces=analyze(n,ps,points)
        outputs.append(out);prepared.append((i,j,pieces))
    # The only access to native factors/actual lines is in final reference grading.
    grading=json.loads(Path(__file__).with_name('grading-reference.json').read_text())
    p,q=sorted(grading['native_reference_primes'])
    v=Q(p,q)
    checked=0
    for out,(i,j,pieces) in zip(outputs,prepared):
        slope_i,slope_j=(grading['active_slopes'][k] for k in (i,j))
        physical=Q(D*D,slope_i*slope_j)
        piece=next(P for P in pieces if P[0]<=v<=P[1])
        assert T(piece,v)==physical
        for test in out["tests"]:
            z=Q(test["z"])
            eps=Q(1,2**((n.bit_length()+1)//2))
            expected=abs(physical-z)<=eps
            if test["candidate_integers"]<=100000:
                assert expected==(p in test['factor_hits'])
                checked+=1
    print(json.dumps({"pairs":outputs,"scanned_queries_checked":checked},sort_keys=True,indent=2))


if __name__=="__main__":
    main()
