"""Rational coefficient comparison in independent formal square-root coordinates."""
from fractions import Fraction as Q
from itertools import product
from math import gcd,prod
import json


def factors(n):
    d=2;out={}
    while d*d<=n:
        while n%d==0:
            out[d]=1+out.get(d,0);n//=d
        d+=1
    if n>1:out[n]=1
    return out


def chi(r,p):
    u=pow(r%p,(p-1)//2,p)
    return (-1 if u==p-1 else u)


def test(n):
    exps=factors(n)
    qs=list(exps)
    units=[r for r in range(1,n) if gcd(r,n)==1]
    masks=list(product((0,1),repeat=len(qs)))
    js=[prod(chi(r,p)**e for p,e in exps.items()) for r in range(n)]
    rows=[[prod(chi(r,p) for p,inc in zip(qs,mask) if inc) for mask in masks] for r in units]
    for h in units:
        for col,mask in enumerate(masks):
            physical=Q(sum(row[col]*js[(r+h)%n] for r,row in zip(units,rows)),len(units))
            formula=Q(1)
            for p,inc in zip(qs,mask):
                if exps[p]%2:
                    formula*=Q(-1 if inc else -chi(h,p),p-1)
                else:
                    formula*=Q(-chi(-h,p) if inc else p-2,p-1)
            assert physical==formula
    labels=[p*((p-2)**2 if exps[p]%2==0 else 1) for p in qs]
    return {'n':n,'unit_shifts':len(units),'basis_equalities':len(units)*len(masks),'walsh_integer_labels':labels}


def cubes(n):
    m=n**3;ps=factors(n);big=factors(m)
    pre={u:[] for u in range(n) if gcd(u,n)==1}
    for h in range(m):
        if gcd(h,m)==1:pre[h%n].append(h)
    assert all(len(v)==n*n for v in pre.values())
    # Both F and J depend only on the residue at the distinct primes.
    for u,lifts in pre.items():
        for h in lifts:
            assert all(chi(h,p)==chi(u,p) for p in ps)
            for r in pre:
                jbig=prod(chi(r+h,p)**e for p,e in big.items())
                jsmall=prod(chi(r+u,p)**e for p,e in ps.items())
                assert jbig==jsmall
    return {'base':n,'power':m,'unit_lifts':sum(map(len,pre.values())),
            'shifted_jacobi_comparisons':sum(map(len,pre.values()))*len(pre)}


if __name__=='__main__':
    print(json.dumps({'correlations':[test(n) for n in (9,15,25,27,45,63,75,105)],
                      'powers':[cubes(9),cubes(15)]},indent=2,sort_keys=True))
