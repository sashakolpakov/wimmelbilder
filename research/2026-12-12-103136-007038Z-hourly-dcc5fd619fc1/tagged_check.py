"""Exact CRT auxiliary-variable and S,T interpolation audit."""
from collections import Counter
from itertools import product
from fractions import Fraction as F
from math import gcd
import json


def wt(x,p):
    return sum(z*z % p == x%p for z in range(p))


def audit(p,q):
    n=p*q
    g=next(z for z in range(1,n) if wt(z,p)==0 and wt(z,q)==2)
    W = Counter(((z*z*pow(g,b,n))%p,(z*z*pow(g,b,n))%q)
                for z,b in product(range(n),range(2)))
    assert W == {(u,v):2*wt(v,q) for u,v in product(range(p),range(q)) if wt(v,q)}
    S=Counter()
    for z in range(n):
        x,y=z*z%p,z*z%q
        if x:
            S[x,y] += F(1,n)
        else:
            S[0,y] += F(p,n*(2*p-1))
            for r in range(1,p):
                S[r*r%p,y] += F(1,n*(2*p-1))
    assert S == {(u,v):F(wt(u,p)**2*wt(v,q),(2*p-1)*q)
                 for u,v in product(range(p),range(q)) if wt(u,p)*wt(v,q)}
    totals=Counter()
    for V in range(n):
        if gcd(V*(V-1),n)!=1:
            continue
        for a,b in ((1,0),(0,1),(2,1),(1,-1)):
            assert gcd(a-b,n)==1
            totals['bank_marks']+=1
            if (a-b*V)%q==0:
                totals['generic_singular']+=1
            if (a-b*V)%p==0:
                totals['dummy_singular']+=1
            if (a-b*V)%n==0:
                totals['globally_singular']+=1
            for l,U,collapsed in ((p,1,True),(q,V%q,False)):
                target=Counter()
                proposal=Counter()
                for A,B in product(range(l),repeat=2):
                    s=(U*U+A*U+B)%l
                    w=(U**4+A*U*U+B)%l
                    weight=wt(s,l)*wt(w,l)
                    if weight:
                        target[s,(a*A+b*B)%l] += weight
                for s,w in product(range(l),repeat=2):
                    if collapsed:
                        factor=wt(s,l)**2
                    else:
                        factor=wt(s,l)*wt(w,l)
                    if not factor:
                        continue
                    if collapsed and (a-b*V)%p==0:
                        A=w
                        B=s-1-A
                    else:
                        A=(w-s-V**4+V**2)*pow(V*V-V,-1,l)%l
                        B=s-V*V-V*A
                    proposal[s,(a*A+b*B)%l]+=factor
                assert target == proposal
    return {'collapsed':p,'generic':q,'tag':g,**totals}


print(json.dumps([audit(5,7),audit(7,5)],indent=2,sort_keys=True))
