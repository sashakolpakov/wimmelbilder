"""Public CM-selected construction of the two quartic curves with a common branch."""
import json
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz_mod_poly_ctx, fmpz_poly


HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/'bielliptic-prescribed-row.py'))
CM=run_path(str(HERE.parents[1]/'cubic-reproducibility-audit/cm-control/select_curves.py'))


def coeffs(h):
    return [int(c) for c in h.coeffs()]


def guard(n,v,name):
    g=gcd(n,int(v))
    if g!=1:
        raise ArithmeticError(name,g)


def cubic_at_root(poly,e,n):
    ctx=fmpz_mod_poly_ctx(n); x=ctx.gen()
    trans=poly.compose(x+e)
    assert not trans[0]
    p,q,r,s=(int(trans[j]) for j in (1,2,3,4))
    guard(n,p,'quartic chart derivative')
    return [q%n,p*r%n,p*p*s%n]


def construct(n):
    sel=CM['select'](n)
    if 'D' not in sel:
        return {"status":"selector_factor" if sel else "selector_miss","selector":sel}
    ctx=fmpz_mod_poly_ctx(n);x=ctx.gen(); inv2=pow(2,-1,n)
    ca,cb=sel['a'],sel['b']
    for retry in range(1024):
        x0=BASE['uniform'](n,f'cm/tensor/anchor/{retry}')
        pole=BASE['uniform'](n,f'cm/tensor/pole/{retry}')
        try:
            d=(x0**3+ca*x0+cb)%n;guard(n,d,'twist')
            aa,bb=d*d*ca%n,d**3*cb%n
            r=d*x0%n;y=d*d%n
            m=(3*x0*x0+ca)*inv2%n
            A=(m*m-2*r)%n;Y=(m*(r-A)-y)%n
            guard(n,Y,'doubled ordinate')
            guard(n,pole,'common branch')
            fd=x**3+aa*x+bb
            assert int(fd(r))==y*y%n and int(fd(A))==Y*Y%n
            assert 2*y*m%n==(3*r*r+aa)%n
            g=x**3-m*x*x+(r-A)*x-Y
            # Norm from the cubic root algebra, evaluated in (x-m) by Taylor expansion.
            beta=x-m
            norm=beta**3+2*m*beta**2+3*r*beta+y
            assert norm==g
            gm=g.compose(-x)
            sextic=fd.compose(A-x*x)
            assert sextic==g*gm
            gZ,gmZ=fmpz_poly(coeffs(g)),fmpz_poly(coeffs(gm))
            for tag,val in [('cubic_discriminant',gZ.discriminant()),('cross_resultant',gZ.resultant(gmZ))]:
                guard(n,val,tag)
            e=pow(pole,-1,n)
            guard(n,int(g(e)),'plus branch')
            guard(n,int(gm(e)),'minus branch')
            inv=pow(-Y,-1,n)
            plus=(1-pole*x)*g*inv
            minus=(1-pole*x)*gm*inv
            diagonal=sextic*(inv*inv%n)
            assert plus*minus==(1-pole*x)**2*diagonal and int(plus[0])==int(minus[0])==int(diagonal[0])==1
            cubics=[cubic_at_root(h,e,n) for h in (plus,minus)]
            other=(A-x)*fd
            cubics.append(cubic_at_root(other,A,n))
            return dict(status='constructed',selector=sel,x0=x0,ell=pole,twist=d,R=[r,y],P=[A,Y],slope=m,
                        trials=retry+1,plus=coeffs(plus),minus=coeffs(minus),diagonal=coeffs(diagonal),
                        other_quotient=coeffs(other),cubics=cubics,selected_quotient=[0,aa,bb])
        except ArithmeticError as err:
            tag,h=err.args
            if h<n:return dict(status='guard_factor',selector=sel,tag=tag,divisor=h,trials=retry+1)
    raise RuntimeError('unable to construct after 1024 whole-modulus guard retries')


def main():
    ph=sha256((HERE/'cm-two-quartics-protocol.md').read_bytes()).hexdigest()
    for panel in ('known','hard','matched','small'):
        if panel=='small':
            path=HERE/'cm-formal-section-small.tsv';rows=[(a,int(b)) for a,b in (l.split() for l in path.read_text().splitlines())]
            ih=sha256(path.read_bytes()).hexdigest()
        else:rows,ih=BASE['inputs'](panel)
        with (HERE/f'cm-two-quartics-{panel}.jsonl').open('w') as dest:
            for name,n in rows:
                tic=process_time();out=construct(n)
                out.update(name=name,n=n,group=panel,protocol=ph,input_sha256=ih,cpu=process_time()-tic)
                print(json.dumps(out,separators=(',',':')),file=dest)


if __name__=='__main__':main()

