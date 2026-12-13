from itertools import combinations
from math import gcd,isqrt
from flint import fmpz_mat,fmpz_poly


def local_keys(n,r,u):
    return [(v*u*r)%n for v in (-2,0,2)]


def cert_tile(n,keys,center,radius,counts):
    """All roots in a closed interval, or an explicit finite lattice-cap error."""
    a,b=keys
    if radius<=16:
        counts["scanned"]+=2*radius+1
        return {h for h in range(center-radius,center+radius+1) if (h-a)*(h-b)%n==0}
    f=fmpz_poly([((center-a)*(center-b))%n,(2*center-a-b)%n,1])
    for m in (1,2,3,4,6,8,12,16):
        d=2*m+2
        rows=[]
        for j in range(m+1):
            co=list(f**j)
            for k in (0,1):
                row=([0]*k+[int(x)*n**(m-j) for x in co])
                rows.append([x*radius**i for i,x in enumerate(row)]+[0]*(d-len(row)))
        reduced=fmpz_mat(rows).lll(delta=0.99,eta=0.51)
        for i in range(min(4,d)):
            v=[int(reduced[i,k]) for k in range(d)]
            if not any(v) or sum(map(abs,v))>=n**m:
                continue
            coeffs=[]
            for k,val in enumerate(v):
                z,rem=divmod(val,radius**k)
                assert rem==0
                coeffs.append(z)
            roots={center+int(x) for x,_ in fmpz_poly(coeffs).roots() if abs(x)<=radius}
            counts["certified_tiles"]+=1
            counts["max_dimension"]=max(counts["max_dimension"],d)
            return {h for h in roots if (h-a)*(h-b)%n==0}
    raise RuntimeError("finite LLL cap without a sufficient shortness certificate")


def window(n,r,u,D,counts,direct=False):
    D=min(D,n//2)
    keys=local_keys(n,r,u)
    roots=set()
    for pair in combinations(keys,2):
        if direct:
            a,b=pair
            roots.update(h for h in range(-D,D+1) if (h-a)*(h-b)%n==0)
            counts["scanned"]+=2*D+1
        else:
            width=max(1,isqrt(n)//64)
            first=-D
            while first<=D:
                last=min(D,first+2*width)
                center=(first+last)//2
                radius=max(center-first,last-center)
                roots.update(h for h in cert_tile(n,pair,center,radius,counts) if first<=h<=last)
                first=last+1
    factors={gcd(h-k,n) for h in roots if h%n not in keys for k in keys}
    factors.discard(1)
    factors.discard(n)
    assert all(x%n in keys for x in roots) or factors
    return roots,sorted(factors)
