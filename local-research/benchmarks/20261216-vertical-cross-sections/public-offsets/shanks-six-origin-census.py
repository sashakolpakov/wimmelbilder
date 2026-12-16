"""Exhaustive one-origin native census on the exclusive six-fibre holdout, after grading."""
from collections import Counter
from fractions import Fraction
from math import prod
from pathlib import Path
from runpy import run_path
import json

from flint import fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
SOURCE=run_path(str(HERE/"shanks-paired-torsion.py"))
N=666137
PRIMES=(751,887)
T=SOURCE["draw"](N,"curve")


def axis(r):
    ring=fmpz_mod_poly_ctx(r); x=ring.gen()
    f=x**3-T*x*x-(T+3)*x-1
    assert (pow(x,r,f)-x).gcd(f).degree()==0
    group=r**3-1
    sums=Counter(regular=0,zero=0,nondegenerate=0)
    locations=[]
    for c in range(r):
        if not c or any(v.gcd(f).degree() for v in (c+x,c-x,c*c+x*x)):
            continue
        u=(c+x)*pow(c-x,group-1,f)%f
        v=(c*c+x*x)*pow(c*c-x*x,group-1,f)%f
        a=2*pow(u,N%group,f)*pow(v,N%group,f)%f
        b=(pow(u,2*N%group,f)+1)%f
        A=[int(a[i]) for i in range(3)];B=[int(b[i]) for i in range(3)]
        det=(B[1]*A[2]-B[2]*A[1])%r
        sums["regular"]+=1
        if det==0:
            sums["zero"]+=1
            locations.append(c)
            if any(A[1:]) and any(B[1:]) and any(
                (A[i]*B[j]-A[j]*B[i])%r for i,j in ((0,1),(0,2),(1,2))):
                sums["nondegenerate"]+=1
    return dict(sums,zero_origins=locations)


def main():
    assert prod(PRIMES)==N
    rows={p:axis(p) for p in PRIMES}
    p,q=PRIMES;ps,qs=rows[p],rows[q]
    success=Fraction(ps["zero"]*(qs["regular"]-qs["zero"])+
                     qs["zero"]*(ps["regular"]-ps["zero"]),N)
    genuine=Fraction(ps.get("nondegenerate",0)*(qs["regular"]-qs["zero"])+
                     qs.get("nondegenerate",0)*(ps["regular"]-ps["zero"]),N)
    print(json.dumps(dict(n=N,t=T,e=N,prime_axis_counts=rows,
                          uniform_regular_draw_split_mass=str(success),
                          uniform_nondegenerate_split_mass=str(genuine),
                          probabilities=[float(success),float(genuine)]),indent=2))


if __name__=="__main__":
    main()

