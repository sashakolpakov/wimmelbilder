from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod
import json


def fval(co,n,x):
    y=1
    for ci in co:
        y=(y*x+ci)%n
    return y


def weight(p,v):
    return 1 if v%p==0 else (2 if pow(v%p,(p-1)//2,p)==1 else 0)


def order(p,u):
    t,j=u%p,1
    while t!=1:
        t=t*u%p
        j+=1
    return j


def analytic(p,u,k,a,delta):
    sites=[pow(u,i,p) for i in range(1,k+1)]
    x,y=pow(u,a,p),pow(u,a+delta,p)
    h=Counter(sites)
    w=lambda b:Q(1+(p-1)*2**(b-1),p)
    s=prod(w(i) for i in h.values())
    if x==y:
        return s,s
    if len(h)<k or (x in h and y in h):
        assert x in h and y in h
        px=Q(1,p)/w(h[x]);py=Q(1,p)/w(h[y])
        return s,s*(px*py+(1-px)*(1-py)*Q(2,p-1))
    def H(t):
        return prod(t-z for z in sites)%p
    offset=(H(x)-H(y))%p
    pmf={offset:Q(1)}
    nonzero=0
    for v in sites:
        def basis(t):
            return prod(t-z for z in sites if z!=v)*pow(prod(v-z for z in sites if z!=v),-1,p)%p
        c=(basis(x)-basis(y))%p
        nonzero += int(c!=0)
        nxt=Counter()
        for old,m in pmf.items():
            for b in range(p):
                nxt[(old+c*b)%p]+=m*Q(weight(p,b),p)
        pmf=nxt
    assert nonzero
    return s,s*pmf[0]


def primes():
    result={}
    for p,k in product((5,7,11),(2,3)):
        total=0
        hits=Counter()
        predicted={}
        for u in range(1,p):
            xs=[pow(u,j,p) for j in range(1,k+1)]
            a=k+2
            for co in product(range(p),repeat=k):
                w=prod(weight(p,fval(co,p,x)) for x in xs)
                total+=w
                for delta in (1,3,4,32):
                    if fval(co,p,pow(u,a,p))==fval(co,p,pow(u,a+delta,p)):
                        hits[delta]+=w
            for delta in (1,3,4,32):
                z,v=analytic(p,u,k,a,delta)
                zz,vv=predicted.get(delta,(0,0))
                predicted[delta]=(zz+z,vv+v)
        r={}
        for delta in (1,3,4,32):
            z,v=predicted[delta]
            assert v/z==Q(hits[delta],total)
            r[delta]=str(v/z)
        result[f"{p},{k}"]=r
    return result


def rings():
    out={}
    for n,pes in ((9,[(3,9)]),(25,[(5,25)]),(35,[(5,5),(7,7)])):
        tests=valuation=0
        for u in range(n):
            if gcd(u,n)!=1:
                continue
            sites=[u,u*u%n]
            for co in product(range(n),repeat=2):
                if any(weight(p,fval(co,p,x))==0 for p,e in pes for x in sites):
                    continue
                for a,s in ((-3,1),(2,-2),(0,0),(37,11)):
                    x,y=pow(u,a,n),pow(u,a+2*n*s,n)
                    dz=(fval(co,n,y)-fval(co,n,x))%n
                    du=(y-x)%n
                    for p,pe in pes:
                        if order(p,u)<=2:
                            assert dz%pe==du%pe==0
                        else:
                            l=pow(u,a,pe); r=pow(u,a+2*n*s,pe)
                            assert (fval(co,pe,r)-fval(co,pe,l)-dz)%pe==0
                            assert (r-l-du)%pe==0
                    tests+=1
                    for p,pe in pes:
                        d=order(p,u)
                        if d>=2 or (pe>p and pow(u,d,p*p)==1) or (2+co[0])%p==0:
                            continue
                        y2=pow(u,a+2*s,pe)
                        dz2=fval(co,pe,y2)-fval(co,pe,pow(u,a,pe))
                        assert gcd(dz2,pe)==gcd(pe,2*s*p)
                        valuation+=1
        out[n]={"covered_queries":tests,"generic_valuation_checks":valuation}
    n=175;u=6;co=(0,-1,1)
    assert all(weight(p,fval(co,p,pow(u,j,p))) for j in range(1,4) for p in (5,7))
    out["mixed_example"]=[gcd(fval(co,n,pow(u,1+lag,n))-fval(co,n,u),n) for lag in (6,1050)]
    assert out["mixed_example"]==[35,175]
    return out


print(json.dumps({"fields":primes(),"rings":rings()},indent=2))
