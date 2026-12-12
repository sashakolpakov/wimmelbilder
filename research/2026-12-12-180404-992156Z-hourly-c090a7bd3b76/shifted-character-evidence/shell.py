"""Exact raw shifted sign on a prescribed fiber for promised balanced semiprimes."""
from math import gcd,isqrt
from random import SystemRandom
from quotient import chi,parameters
from roots import RootSearch


def raw_at(n,ell,c,rng=None):
    """Return sign (zero included) and certificate diagnostics; None means empty."""
    rng=SystemRandom() if rng is None else rng
    epsilon,d=parameters(n,ell)
    c%=ell
    search=RootSearch(n)
    records=[]
    def finish(output,branch,hit=None):
        return output,dict(branch=branch,progressions=records,verified_factor=hit,**search.stats())
    discr=(c*c-4*d)%ell
    if chi(discr,ell)!=1:
        return finish(None,"empty")
    root=pow(discr,(ell+1)//4,ell)
    tags=sorted({((-c+root)*pow(2,-1,ell))%ell,((-c-root)*pow(2,-1,ell))%ell})
    upper=isqrt(n)
    inv=pow(ell,-1,n)
    for tag in tags:
        low=-((tag-2)//ell)
        high=(upper-tag)//ell
        if low>high:
            records.append(dict(residue=tag,index_count=0))
            continue
        records.append(dict(residue=tag,index_count=high-low+1))
        shift=tag*inv%n
        for v in search.interval(low+shift,high+shift):
            x=v-shift
            value=tag+ell*x
            factor=gcd(v,n)
            if not (2<=value<=upper and 1<factor<n):
                raise ArithmeticError("invalid verified factor")
            p,q=sorted((factor,n//factor))
            return finish(0 if (p+epsilon*q+c)%ell==0 else (1 if rng.getrandbits(1) else -1),
                          "verified-gcd",p)
    return finish(1 if rng.getrandbits(1) else -1,"clear")
