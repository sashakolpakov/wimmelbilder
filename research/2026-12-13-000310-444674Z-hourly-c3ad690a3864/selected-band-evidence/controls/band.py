"""Public factor-or-band contractor. No factorization or reference input here."""
from fractions import Fraction as F
from math import gcd,isqrt
from flint import fmpz_mat,fmpz_poly


def polynomial(square=False):
    c={(0,0):F(1)}
    for s in (-2,2):
        c[s,0]=c[0,s]=F(1,6)
        for t in (-2,2):
            c[s,t]=F(1,20)
    if square:
        out={}
        for (u,v),a in c.items():
            for (s,t),b in c.items():
                out[u+s,v+t]=out.get((u+s,v+t),F(0))+a*b
        return out
    return c


def small_roots(n,a,c,u,v,lo,hi):
    """Complete root list with checked integer-polynomial vanishing certificate."""
    center=(lo+hi)//2
    radius=max(center-lo,hi-center)
    if radius==0:
        roots=[center] if ((c+a*center-u)*(c+a*center-v))%n==0 else []
        return roots,{"dimension":0,"radius":0,"l1":0,"modulus_power":0}
    ainv=pow(a,-1,n)
    base=(c+a*center)%n
    coeff=[((base-u)*(base-v)*ainv*ainv)%n,((2*base-u-v)*ainv)%n,1]
    f=fmpz_poly(coeff)
    for m in (2,4,8,16,32):
        dim=2*(m+1)
        rows=[]
        for i in range(m+1):
            pol=(f**i)*n**(m-i)
            for j in (0,1):
                rows.append([int(pol[t-j])*radius**t if j<=t<=j+pol.degree() else 0
                             for t in range(dim)])
        reduced=fmpz_mat(rows).lll(delta=.99,eta=.51)
        for i in range(min(dim,4)):
            vector=[int(reduced[i,j]) for j in range(dim)]
            norm=sum(map(abs,vector))
            if norm==0 or norm>=n**m:
                continue
            h=[z//radius**j for j,z in enumerate(vector)]
            assert all(h[j]*radius**j==z for j,z in enumerate(vector))
            integer_roots=fmpz_poly(h).roots()
            roots=sorted(center+int(x) for x,_ in integer_roots
                         if lo<=center+int(x)<=hi and
                         ((c+a*(center+int(x))-u)*(c+a*(center+int(x))-v))%n==0)
            return roots,{"dimension":dim,"radius":radius,"l1":norm,"modulus_power":m}
    raise RuntimeError("registered lattice ceiling exhausted")


def band_or_factor(n,coefficients,a,c,W,audit=None):
    """Return exact energy after clearance, or a verified proper divisor."""
    assert 1<=W<=n
    a%=n
    c%=n
    divisor=gcd(a,n)
    if 1<divisor<n:
        return {"factor":divisor,"reason":"nonunit step"}
    assert divisor==1
    D=max(max(abs(u),abs(v)) for u,v in coefficients)
    for small in range(2,2*D+1):
        divisor=gcd(n,small)
        if 1<divisor<n:
            return {"factor":divisor,"reason":"small native factor"}
    pairs=sorted({tuple(sorted((u,v))) for u,v in coefficients if u!=v})
    block=max(1,isqrt(n)//32)
    calls=0
    dimensions=[]
    for lo in range(0,W,block):
        hi=min(W-1,lo+block-1)
        for u,v in pairs:
            roots,certificate=small_roots(n,a,c,u,v,lo,hi)
            calls+=1
            dimensions.append(certificate["dimension"])
            if audit is not None:
                audit(n,a,c,u,v,lo,hi,roots,certificate)
            for z in roots:
                divisor=gcd(n,c+a*z-u)
                if 1<divisor<n:
                    return {"factor":divisor,"reason":"certified mixed root",
                            "root_index":z,"pair":[u,v],"listing_calls":calls,
                            "maximum_dimension":max(dimensions)}
    sharp=F(0)
    triangular=F(0)
    ainv=pow(a,-1,n)
    diag=[]
    for (u,v),coefficient in sorted(coefficients.items()):
        if u!=v:
            continue
        z=((u-c)*ainv)%n
        if z<W:
            weight=1-F(abs(2*z-(W-1)),2*W)
            sharp+=coefficient*coefficient
            triangular+=(coefficient*weight)**2
            diag.append([u,z])
    return {"sharp":[sharp.numerator,sharp.denominator],
            "triangular":[triangular.numerator,triangular.denominator],
            "diagonal_sites":diag,"listing_calls":calls,
            "maximum_dimension":max(dimensions,default=0)}
