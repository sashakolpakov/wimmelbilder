"""Exact comparisons of physical evaluation gcds and shared-orbit block laws."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
import json


def a_value(n, coeff, x):
    y = 1
    for c in coeff:
        y = (y*x+c) % n
    return y


def w(p, x):
    return 1 if x % p == 0 else (2 if pow(x % p, (p-1)//2,p)==1 else 0)


def block(p,h):
    return F(1+(p-1)*2**(h-1),p)


def normalize(counter):
    t = sum(counter.values())
    return {i:F(x,t) for i,x in counter.items() if x}


def order(p,u):
    x = u
    j = 1
    while x != 1:
        x = x*u % p
        j += 1
    return j


def prime(p,k):
    physical, theo = Counter(), Counter()
    for u in range(1,p):
        x = [pow(u,j,p) for j in range(1,k+1)]
        for coeff in product(range(p),repeat=k):
            z = [a_value(p,coeff,t) for t in x]
            physical[tuple(y==0 for y in z),z[0]==z[1],u==1] += prod(w(p,y) for y in z)
    for d in range(1,p):
        if (p-1) % d:
            continue
        multiplicity = sum(gcd(a,d)==1 for a in range(1,d+1))
        labels = [j % d for j in range(k)]
        used = min(d,k)
        for zeros in product((False,True),repeat=used):
            weight = F(multiplicity)
            for j,zero in enumerate(zeros):
                h=labels.count(j)
                weight *= F(1,p) if zero else block(p,h)-F(1,p)
            flags = tuple(zeros[z] for z in labels)
            if d==1:
                same=F(1)
            elif flags[0] or flags[1]:
                same=F(flags[0] and flags[1])
            else:
                same=F(2,p-1)
            theo[flags,True,d==1] += weight*same
            theo[flags,False,d==1] += weight*(1-same)
    assert normalize(physical) == normalize(theo)
    dist=normalize(physical)
    return (sum(v for (flags,e,o),v in dist.items() if any(flags)),
            sum(v for (flags,e,o),v in dist.items() if e),
            {flags:sum(v for (s,e,o),v in dist.items() if s==flags)
             for flags in product((False,True),repeat=k)})


def ring(n,primes,field):
    units=[a for a in range(n) if gcd(a,n)==1]
    gc=Counter()
    mono=Counter()
    gauges=0
    for u in units:
        a,b=u,u*u%n
        for c,d in product(range(n),repeat=2):
            coeff=c,d
            z1,z2=(a_value(n,coeff,x) for x in (a,b))
            mass=prod(w(p,z1)*w(p,z2) for p in primes)
            gc[gcd(z1,n),gcd(z2,n)] += mass
            for g in units:
                s=g*g
                newcoeff=((s*c+(1-s)*(-a-b))%n,(s*d+(1-s)*a*b)%n)
                assert a_value(n,newcoeff,a)==s*z1%n
                assert a_value(n,newcoeff,b)==s*z2%n
                gauges+=1
            if gcd(z1*z2,n)==1:
                for v1,v2 in product(units,repeat=2):
                    if z1*v1*v1%n!=1 or z2*v2*v2%n!=1:
                        continue
                    t=v1*v1*pow(v2,-1,n)%n
                    assert z1*z1*pow(z2,-1,n)%n==pow(t,-2,n)
                    mono[t]+=1
    gd=normalize(gc)
    for p in primes:
        for flags in product((False,True),repeat=2):
            assert sum(v for (x,y),v in gd.items() if ((x%p==0),(y%p==0))==flags)==field[p,2][2][flags]
    if n==9:
        assert any(3 in key for key in gd)
    assert set(mono)==set(units) and len(set(mono.values()))==1
    return {"gcd_probability":{f"{x},{y}":str(v) for (x,y),v in sorted(gd.items())},
            "unit_monomial_count_per_residue":next(iter(mono.values())),
            "checked_monic_gauges":gauges}


def main():
    field={(p,k):prime(p,k) for p,k in product((3,5,7),(2,3))}
    summary={f"{p},{k}":{"any_zero":str(v[0]),"first_two_equal":str(v[1])}
             for (p,k),v in field.items()}
    print(json.dumps({"fields":summary,
                      "rings":{n:ring(n,ps,field) for n,ps in ((9,[3]),(15,[3,5]))}},
                     indent=2,sort_keys=True))


if __name__=="__main__":
    main()
