"""Independent dense multivariate modular multiplication and homogeneous quartic check."""
from itertools import combinations,product
from fractions import Fraction
from math import prod
from pathlib import Path
from time import process_time
import argparse
import json
import runpy
from flint import fmpz_mod_poly_ctx, fmpz_poly
here=Path(__file__).resolve().parent
main=runpy.run_path(str(here/'elliptic-four-curve.py'))


def direct(n,r,models):
    k=len(models); dim=3**k
    exps=list(product(range(3), repeat=k)); ctx=fmpz_mod_poly_ctx(r)
    addresses=[sum(j*5**(k-1-i) for i,j in enumerate(e)) for e in exps]
    reduce=[]
    for e in product(range(5), repeat=k):
        options=[[(d,1)] if d<3 else [(d-2,-a),(d-3,-b)] for d,(a,b) in zip(e,models)]
        reduce.append([(sum(t[0]*3**(k-1-i) for i,t in enumerate(parts)),prod(t[1] for t in parts)%r) for parts in product(*options)])
    def mul(left,right):
        def enc(v):
            c=[0]*(addresses[-1]+1)
            for i,z in zip(addresses,v):c[i]=z
            return ctx(c)
        H=enc(left)*enc(right);vals=[0]*dim
        for z,terms in zip(H.coeffs(),reduce):
            z=int(z)
            for j,w in terms:vals[j]+=z*w
        return [v%r for v in vals]
    one=[1]+[0]*(dim-1);base=one.copy()
    for i in range(k):base[3**i]=1
    curr=one
    for bit in bin(n)[2:]:
        curr=mul(curr,curr)
        if bit=='1':curr=mul(curr,base)
    return curr, lambda v:mul(v,base)


def geometric_discriminant(m,r):
    def cayley(v):
        # Direct quartic Cayley formula, independent of matrix-pencil reduction.
        a,b,c,d,e,f,g,h=v
        return (a*a*h*h+b*b*g*g+c*c*f*f+d*d*e*e
                -2*(a*b*g*h+a*c*f*h+a*d*e*h+b*c*f*g+b*d*e*g+c*d*e*f)
                +4*(a*d*f*g+b*c*e*h))
    zz=fmpz_poly([0,1])
    p=cayley([m[i]+zz*m[i+8] for i in range(8)])
    coeff=[int(p[i])%r for i in range(5)]
    # A GL2 shear puts a nonzero quartic coefficient at infinity. Its
    # determinant is one, preserving the homogeneous discriminant.
    for s in range(5):
        pp=sum((c*zz**i*(1+s*zz)**(4-i) for i,c in enumerate(coeff)),fmpz_poly([]))
        pp=fmpz_poly([int(t)%r for t in pp.coeffs()])
        if pp.degree()==4:return 27*int(pp.discriminant())%r
    assert not any(coeff)
    return 0


def check_one(row,p,q):
    n=int(row['n']); assert n==p*q
    scores=0;coordinates=0;proper=0
    for r in (p,q):
        curves=[[Fraction(c) for c in main['MODELS'][str(d)]['coefficients']] for d in row['family']]
        models=[tuple(t.numerator*pow(t.denominator,-1,r)%r for t in pair) for pair in curves]
        modn=[tuple(t.numerator*pow(t.denominator,-1,n)%n for t in pair) for pair in curves]
        for k in range(1,5):
            for ix in combinations(range(4),k):
                mm=[models[i] for i in ix]
                native,advance=direct(n,r,mm)
                full=main['tensor_power']([modn[i] for i in ix],n)
                labels=row['values'][''.join(map(str,ix))]
                for j in range(8):
                    assert native==[z%r for z in full];coordinates+=len(native)
                    observed=main['scores'](native,k,r)
                    if k==4:
                        indices=[sum(d*3**(3-i) for i,d in enumerate(e)) for e in product((1,2),repeat=4)]
                        assert geometric_discriminant([native[i] for i in indices],r)==observed['schlafli']
                    for name,z in observed.items():
                        hits={step:int(g) for step,g in labels.get(name,[])}
                        g=hits.get(j,1)
                        assert (g%r==0)==(z==0) and n%g==0
                        proper+=int(1<g<n and g%r==0);scores+=1
                    if j<7:
                        native=advance(native);full=[(x+y)%n for x,y in zip(full,main['translation'](full,[modn[i] for i in ix],n))]
    return dict(id=row['id'],checked_coordinates=coordinates,score_tests=scores,proper_observations=proper)


def has_four_only(row):
    n=int(row['n'])
    return set(len(ix) for ix,v in row.get('values',{}).items() for hits in v.values() for _,g in hits if 1<int(g)<n)=={4}


if __name__=='__main__':
    run={}
    for cohort,prefix in [('ordinary','tensor-power-rank-repeat-grade'),('small','elliptic-four-curve-small-key')]:
        keys={s[0]:tuple(map(int,s[1:3])) for s in (v.split() for v in (here/(prefix+'.tsv')).read_text().splitlines())}
        records=list(map(json.loads,(here/f'elliptic-four-curve-{cohort}.jsonl').read_text().splitlines()))
        panel=records[:2]+[r for r in records[2:] if has_four_only(r)]
        run[cohort]=[check_one(r,*keys[r['id']]) for r in panel]
    (here/'elliptic-four-curve-grade.json').write_text(json.dumps(run,indent=1)+'\n')
    print(run)
