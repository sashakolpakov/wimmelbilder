"""Rank and hyperdeterminant probes in the tensor of four elliptic two-torsion cubics."""
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd
from pathlib import Path
from time import process_time
import argparse
import json

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
MODELS = json.loads((HERE.parent.parent/'cubic-reproducibility-audit/two-cm-torsion-orbits-dec15/models.json').read_text())
MENU = (-11, -19, -43, -67, -163)
DEPTH = 8


def select(n):
    neg = [d for d in MENU if fmpz(d).jacobi(n) < 0]
    pos = [d for d in MENU if fmpz(d).jacobi(n) > 0]
    pair = [neg[0], pos[0]] if neg and pos else list(MENU[:2])
    return pair+[d for d in MENU if d not in pair][:2]


def translation(v, models, n):
    """Multiply the coefficient vector by the sum of the X_i, row-major basis order."""
    out = [0]*len(v)
    for axis,(a,b) in enumerate(models):
        width = 3**(len(models)-1-axis)
        for start in range(0,len(v),3*width):
            for i in range(start,start+width):
                top = v[i+2*width]
                out[i] -= b*top
                out[i+width] += v[i] - a*top
                out[i+2*width] += v[i+width]
    return [z%n for z in out]


def traces(models,d,n):
    """Power sums of the sums of independently chosen roots."""
    prior = [1]+[0]*d
    for a,b in models:
        single = [3,0,-2*a]
        for i in range(3,d+1):
            single.append((-a*single[i-2]-b*single[i-3])%n)
        prior=[sum(comb(i,j)*prior[j]*single[i-j] for j in range(i+1))%n for i in range(d+1)]
    return prior


def tensor_power(models,n):
    d=3**len(models)
    moments=traces(models,d,n)
    coeff=[1]
    for i in range(1,d+1):
        coeff.append(-sum(coeff[i-j]*moments[j] for j in range(1,i+1))*pow(i,-1,n)%n)
    ring=fmpz_mod_poly_ctx(n)
    p=ring([1,1]).pow_mod(n,ring(coeff[::-1]))
    # Horner lift of the reduced polynomial in the written tensor basis.
    v=[0]*d
    for z in reversed(p.coeffs()):
        v=translation(v,models,n)
        v[0]=(v[0]+int(z))%n
    return v


def det2(vals,n):
    a,b,c,d=vals
    return (a*d-b*c)%n


def cayley(vals,n):
    a,b=vals[:4],vals[4:]
    A,C=det2(a,n),det2(b,n)
    B=det2([x+y for x,y in zip(a,b)],n)-A-C
    return (B*B-4*A*C)%n


def schlafli(vals,n):
    first,second=vals[:8],vals[8:]
    def sample(t):
        return cayley([x+t*y for x,y in zip(first,second)],n)
    a,e=cayley(second,n),cayley(first,n)
    plus,minus=sample(1),sample(-1)
    half=pow(2,-1,n)
    c=((plus+minus)*half-a-e)%n
    bd=(plus-minus)*half % n
    b=(sample(2)-16*a-4*c-2*bd-e)*pow(6,-1,n)%n
    d=(bd-b)%n
    I=(12*a*e-3*b*d+c*c)%n
    J=(72*a*c*e+9*b*c*d-27*a*d*d-27*b*b*e-2*c**3)%n
    return (4*I**3-J*J)%n


def scores(v,k,n):
    if k==1:
        return {f'coefficient-{i}':z for i,z in enumerate(v)}
    grid=list(product((1,2),repeat=k))
    mix=[v[sum(d*3**(k-1-i) for i,d in enumerate(ds))] for ds in grid]
    if k==2:
        return {'pair-det3':int(fmpz_mat(3,3,v).det())%n,'pair-mixed-det2':det2(mix,n)}
    if k==3:
        return {'cayley':cayley(mix,n)}
    shared={'schlafli':schlafli(mix,n)}
    for partner in (1,2,3):
        rows=[0,partner]
        cols=[i for i in range(4) if i not in rows]
        ordered=sorted(range(16),key=lambda j:tuple(grid[j][i] for i in rows+cols))
        shared[f'flatten-0{partner}']=int(fmpz_mat(4,4,[mix[j] for j in ordered]).det())%n
    return shared


def run(label,n):
    start=process_time()
    for v in range(2,82):
        g=gcd(n,v)
        if 1<g<n:
            return dict(id=label,n=str(n),guard=['Newton',g],cpu_s=process_time()-start)
    family=select(n)
    mod=[]
    for d in family:
        A,B=map(Fraction,MODELS[str(d)]['coefficients'])
        for v in (d,A.denominator,B.denominator):
            g=gcd(v,n)
            if g!=1:
                return dict(id=label,n=str(n),guard=['curve',g],cpu_s=process_time()-start)
        mod.append(tuple(c.numerator*pow(c.denominator,-1,n)%n for c in (A,B)))
    results={}
    for k in range(1,5):
        for ix in combinations(range(4),k):
            models=[mod[i] for i in ix]; v=tensor_power(models,n)
            samples={}
            for h in range(DEPTH):
                for name,s in scores(v,k,n).items():
                    g=gcd(s,n)
                    if g!=1:
                        samples.setdefault(name,[]).append([h,str(g)])
                        assert n%g==0
                if h+1<DEPTH:
                    v=[(a+b)%n for a,b in zip(v,translation(v,models,n))]
            results[''.join(str(i) for i in ix)]=samples
    return dict(id=label,n=str(n),family=family,values=results,cpu_s=round(process_time()-start,6))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',type=Path)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    with args.out.open('x') as f:
        for line in args.panel.read_text().splitlines():
            label,n=line.split()
            print(json.dumps(run(label,int(n)),separators=(',',':')),file=f,flush=True)
