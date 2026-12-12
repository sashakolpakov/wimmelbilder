"""Independent exact finite field and prime-square checks, Python standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod
import json

MARKS = (((1,0),(0,1)), ((1,-1),(2,1)), ((0,1),(3,1)))


def weight(value, p):
    v = value % p
    if not v:
        return 1
    return 2 if pow(v,(p-1)//2,p) == 1 else 0


def field_case(p, h, marks):
    t = len(marks)
    good = [u for u in range(2,p) if all((a-b*u)%p for a,b in marks)]
    if not good:
        return None
    mu = {s:F(weight(s,p),p) for s in range(p) if weight(s,p)}
    nu = {s:F(weight(s,p)**2,2*p-1) for s in mu}
    e = sum(mu[s]**2/nu[s] for s in mu)
    assert e == 1+F(p-1,2*p*p)
    assert all(mu[s]**2/nu[s]/e == F(2,p+1) for s in mu)
    kernels = {}
    direct = Counter()
    for u in good:
        row_laws = []
        for mark in list(marks)+[None]*(h-t):
            row = Counter()
            for A,B in product(range(p), repeat=2):
                S = (u*u+A*u+B)%p
                W = (u**4+A*u*u+B)%p
                if weight(S,p)*weight(W,p):
                    key = (S, (mark[0]*A+mark[1]*B)%p if mark else None)
                    row[key] += weight(S,p)*weight(W,p)
            assert sum(row.values()) == p*p
            row_laws.append(row)
        for keys in product(*(row.keys() for row in row_laws)):
            direct[keys] += prod(row[key] for row,key in zip(row_laws,keys))
        for j,(a,b) in enumerate(marks):
            for S,T in product(mu,range(p)):
                A=(T-b*(S-u*u))*pow(a-b*u,-1,p)%p
                W=(S+(u*u-u)*A+u**4-u*u)%p
                kernels[u,j,S,T] = weight(W,p)
    norm = len(good)*p**(2*h)
    second = sum(F(mass,norm)**2/prod(nu[S]*(F(1,p) if T is not None else 1)
                                        for S,T in keys) for keys,mass in direct.items())
    gram = F(0)
    for u,v in product(good,repeat=2):
        factors = []
        for j in range(t):
            k=sum(kernels[u,j,S,T]*kernels[v,j,S,T] for S in mu for T in range(p))
            factors.append(F(k,p*len(mu)))
        gram += prod(factors)
    assert second == e**h*gram/len(good)**2
    return {'second':str(second),'bad_parents':p-2-len(good)}


def lift_cases(p):
    n=p*p
    tables=entries=0
    for u in range(n):
        if u%p == 0:
            continue
        for a,b in (MARKS[0][0],MARKS[0][1],MARKS[1][0]):
            if not (a-b*u)%p:
                continue
            data=defaultdict(Counter)
            for A,B in product(range(n),repeat=2):
                S=(u*u+A*u+B)%n
                T=(a*A+b*B)%n
                W=(u**4+A*u*u+B)%n
                w=weight(S,p)*weight(W,p)
                if w:
                    data[S%p,T%p][S//p,T//p] += w
            for fiber in data.values():
                assert len(fiber)==p*p and len(set(fiber.values())) == 1
            tables+=1
            entries+=len(data)
    return {'modulus':n,'tables':tables,'positive_field_fibers':entries}


cases=[]
for p in (5,7):
    for h in (1,2):
        for t in range(h+1):
            for menu in MARKS:
                v=field_case(p,h,menu[:t])
                cases.append({'p':p,'h':h,'marks':menu[:t],'law':v})
print(json.dumps({'field_cases':cases,'lift_cases':[lift_cases(3),lift_cases(5)]},
                 sort_keys=True,indent=2))
