from fractions import Fraction as Q
from itertools import product
from math import gcd,lcm,prod
from collections import Counter
import json

from check import a_value,block,w,order

PAIRS=((2,1),(3,2),(12,1),(2**31+1,1))

def flags(p,delta):
    return tuple(i for i,(d,b) in enumerate(PAIRS) if pow(delta,d,p)==b%p)

def local(p,k):
    raw,table=Counter(),Counter()
    fs=[flags(p,t) for t in range(p)]
    for u in range(1,p):
        sites=[pow(u,j,p) for j in range(1,k+1)]
        for coeff in product(range(p),repeat=k):
            z=[a_value(p,coeff,t) for t in sites]
            raw[fs[(z[0]-z[1])%p]]+=prod(w(p,x) for x in z)
        d=order(p,u)
        visits=tuple(1+(k-1-j)//d for j in range(min(d,k)))
        weight=prod(block(p,h) for h in visits)
        if d==1:
            table[fs[0]]+=weight
            continue
        def pmf(j,x):
            h=visits[j]
            return Q(w(p,x)**h,p)/block(p,h)
        for x,y in product(range(p),repeat=2):
            table[fs[(x-y)%p]] += weight*pmf(0,x)*pmf(1,y)
    a={t:Q(v,sum(raw.values())) for t,v in raw.items() if v}
    b={t:v/sum(table.values()) for t,v in table.items() if v}
    assert a==b
    chance=1-a.get((),0)
    assert chance<=sum(Q(2*gcd(d,p-1),p-1) for d,b in PAIRS)
    return str(chance)

def large(p,d):
    s,H=1,128
    B=4*s*H
    E=d*lcm(*range(1,B+1))
    m=(p-1)//gcd(p-1,d)
    h=1-(1-Q(1,m))**H*(1-Q(gcd(E,p-1),p-1))
    if m<=B:
        assert h==1
    if h<1:
        assert m>B and h>=Q(H,2*m)
        assert Q(2,m)/h<=Q(1,8)
    return {"p":p,"exponent":d,"image_size":m,"certain":h==1}

out={"union_probabilities":{f"{p},{k}":local(p,k) for p,k in product((5,7,11,13),(2,3))},
     "ticket_cases":[large(p,d) for p,d in product((257,65537,1000003),(1,6))]}
print(json.dumps(out,indent=2,sort_keys=True))
