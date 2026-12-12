from collections import Counter
from fractions import Fraction as F
from math import gcd,prod
import json

def run(n):
    ps=[p for p in range(3,n+1,2) if n%p==0 and all(p%d for d in range(2,int(p**.5)+1))]
    counts=Counter(tuple(p for p in ps if a%p==0 or b%p==0)
                   for a in range(n) for b in range(n))
    def keep(p):
        h=1-(1-F(1,p))**2
        prob=F(3,2*(p+1))/h
        assert 0<=prob<=1
        return 1-prob
    success=sum(F(v,n*n)*prod(keep(p) for p in t) for t,v in counts.items())
    c=prod(1-F(3,2*(p+1)) for p in ps)
    assert success==c
    targets=0
    for b in range(n):
        if gcd(n,b)>1: continue
        s=lambda p:1 if pow(b,(p-1)//2,p)==1 else -1
        r=prod(F(p+1,(2*p-1)*(p-1)) for p in ps if s(p)<0)
        direct=prod(F(p+(p-1)*s(p),2*(p+s(p))) for p in ps)
        assert success*r==direct and success*r*r/direct**2-1 == 1/c-1
        targets+=1
    return {'n':n,'ticket_pairs':n*n,'targets':targets,'c':str(c),'relative_variance':str(1/c-1)}
print(json.dumps([run(n) for n in (9,15,25,35,45,77,105)],sort_keys=True,indent=2))
