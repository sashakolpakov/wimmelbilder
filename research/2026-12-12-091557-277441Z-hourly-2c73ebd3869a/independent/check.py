from itertools import product
from fractions import Fraction
from math import gcd, prod
import json
import sympy as sp


def unit_table():
    n=101*103
    L=(2*n-1).bit_length()
    d=(-pow(101,-1,103)%103)*101
    def runs(x):
        ok=[True]*n
        counts=[]
        for j in range(2*L+1):
            for v in range(n):
                if ok[v]:
                    ok[v]=gcd(v+j*x,n)==1
            counts.append(sum(ok))
        return counts
    ratios=[Fraction(a,b) for a,b in zip(runs(d+1),runs(d))]
    # Keep an overparameterized proof of (nonunique) numerator-denominator pairs.
    eqs=[]
    for j,r in enumerate(ratios,1):
        row=[j**i for i in range(L+1)]
        eqs.append([r.denominator*t for t in row]+[-r.numerator*t for t in row])
    ns=sp.polys.matrices.DomainMatrix.from_Matrix(sp.Matrix(eqs)).nullspace().to_Matrix()
    x=sp.Symbol('x')
    for idx in {0,ns.rows-1}:
        a,b=(sum(ns[idx,i+shift]*x**i for i in range(L+1)) for shift in [0,L+1])
        result=sp.cancel(a/b)
        u,v=sp.fraction(result)
        assert set(sp.polys.polytools.ground_roots(u))=={101}
        assert set(sp.polys.polytools.ground_roots(v))=={103}
        assert all(result.subs(x,j)==sp.Rational(r.numerator,r.denominator)
                   for j,r in enumerate(ratios,1))
    return {"D":d,"rows":len(ratios),"nullity":ns.rows,"roots":[101,103]}


def ch(p,x):
    t=pow(x%p,(p-1)//2,p)
    return t if t<2 else -1


def parity():
    ps=(11,13,17); es=(1,2,1)
    square=lambda x:x*x
    pair=lambda x:(x+1)*(x+2)
    linear1=lambda x:x+1
    linear2=lambda x:x+2
    sums=[]
    for collapse in (set(),{11},{11,17}):
        total=clean=0
        for v in product(*[[0] if p in collapse else range(p) for p in ps]):
            total+=1
            def jac(q,at):
                return prod(ch(p,q(x))**e for p,e,x in zip(ps,es,at))
            s,b=jac(square,v),jac(pair,v)
            a,c= (linear1,linear2) if b==1 else (linear2,linear1)
            first,second=jac(a,v),jac(c,v)
            assert b==first*second
            if collapse:
                assert s==0
            if any((x*(x+1)*(x+2))%p==0 for p,x in zip(ps,v) if p not in collapse):
                continue
            clean+=1
            if not collapse:
                assert s==1
            assert second==first*b
            if collapse=={11,17}:
                assert all(jac(q,v)==jac(q,(0,0,0)) for q in (square,pair,a,c))
        sums.append([total,clean])
    return sums


print(json.dumps({"unit_table":unit_table(),"parity_total_and_root_free":parity()},indent=2))
