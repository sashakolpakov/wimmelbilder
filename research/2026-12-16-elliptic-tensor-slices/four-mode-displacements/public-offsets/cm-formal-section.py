"""Literal formal multiplication on y²=x³−x by scaled division polynomials."""
from functools import cache
from hashlib import sha256
import json
from math import factorial, gcd
from pathlib import Path
import runpy
from time import process_time
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
BASE=runpy.run_path(str(HERE/'bielliptic-prescribed-row.py'))


def formal_series(n,m,bound):
    """Return H with t([m]P(t)) = t H(t^4) through degree bound."""
    precision=(bound-1)//4+1
    ring=fmpz_mod_poly_ctx(n)
    one,v=ring([1]),ring.gen()
    def times(a,b):
        return a.mul_low(b,precision)
    def power(a,j):
        return a.pow_trunc(j,precision)
    X=one
    inverse2=pow(2,-1,n)
    depth=1
    while depth<precision:
        depth=min(2*depth,precision)
        correction=(X.mul_low(X,depth)-X-v).mul_low((2*X-1).inverse_series_trunc(depth),depth)
        X=(X-correction).truncate(depth)
    Y=-X
    inv2Y=(2*Y).inverse_series_trunc(precision)
    psi={0:ring([]),1:one,2:2*Y,
         3:(3*power(X,4)-6*times(v,power(X,2))-v**2).truncate(precision),
         4:4*times(Y,power(X,6)-5*times(v,power(X,4))-5*times(v**2,power(X,2))+v**3)}
    @cache
    def psi_at(i):
        if i in psi:
            return psi[i]
        h=i//2
        if i%2:
            return times(psi_at(h+2),power(psi_at(h),3))-times(psi_at(h-1),power(psi_at(h+1),3))
        diff=times(psi_at(h+2),power(psi_at(h-1),2))-times(psi_at(h-2),power(psi_at(h+1),2))
        return times(times(psi_at(h),inv2Y),diff)
    if m<3:
        raise ValueError("division-polynomial output requires m>=3")
    pm=psi_at(m)
    phi=times(X,power(pm,2))-times(psi_at(m+1),psi_at(m-1))
    omega=times(inv2Y*inverse2,times(psi_at(m+2),power(psi_at(m-1),2))
                -times(psi_at(m-2),power(psi_at(m+1),2)))
    result=-times(times(phi,pm),omega.inverse_series_trunc(precision))
    assert int(result[0])==m%n
    return result


def arc_coefficient(n,terms,d,c0,c1):
    """Sum exact binomial weights for the chosen rational substitution."""
    # Only nonzero entries of [N] contribute, but this method computes the whole prefix.
    def multiply(a,b):
        return ((a[0]*b[0]+d*a[1]*b[1])%n,(a[0]*b[1]+a[1]*b[0])%n)
    def cpow(e):
        cur=(c0,c1);acc=(1,0)
        while e:
            if e%2:
                acc=multiply(acc,cur)
            cur=multiply(cur,cur)
            e//=2
        return acc
    from math import comb
    re=im=0
    for j,w in terms:
        a,b=cpow(n-j)
        coeff=w*(comb(n-1,j-1)%n)
        re=(re+coeff*a)%n;im=(im+coeff*b)%n
    return dict(D=d,c0=c0,c1=c1,real=re,imag=im,factor=gcd(gcd(n,re),im))


def run(n):
    tic=process_time()
    series=formal_series(n,n,n)
    terms=[(4*i+1,int(x)) for i,x in enumerate(series.coeffs()) if int(x)]
    compile_time=process_time()-tic
    first=terms[0][0] if terms else None
    arcs=[(0,0,0),(0,1,0)]
    for i in range(2):
        arcs.append(tuple(BASE['uniform'](n,f'formal/arcs/{i}/{s}') for s in ('D','c0','c1')))
    records=[arc_coefficient(n,terms,*arc) for arc in arcs]
    return dict(n=n,first=first,first_gcd=gcd(n,terms[0][1]) if terms else None,
                nonzero_count=len(terms),arcs=records,series_cpu=compile_time,
                full_cpu=process_time()-tic)


if __name__=='__main__':
    protocol=sha256((HERE/'cm-formal-section-protocol.md').read_bytes()).hexdigest()
    with (HERE/'cm-formal-section-small.jsonl').open('w') as out:
        for line in (HERE/'cm-formal-section-small.tsv').read_text().splitlines():
            name,n=line.split()
            row=run(int(n));row.update(name=name,protocol_sha256=protocol)
            print(json.dumps(row,separators=(',',':')),file=out,flush=True)
    with (HERE/'cm-formal-section-shallow.jsonl').open('w') as out:
        for group in ('known','matched','hard'):
            panels,input_hash=BASE['inputs'](group)
            for name,n in panels:
                g=gcd(n,factorial(32))
                print(json.dumps(dict(name=name,panel=group,n=str(n),degree=32,factorial_gcd=g,
                                      zero_series_certified=g==1,input_sha256=input_hash,
                                      protocol_sha256=protocol)),file=out)
