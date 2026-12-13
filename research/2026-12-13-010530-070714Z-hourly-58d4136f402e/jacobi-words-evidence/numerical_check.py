from collections import Counter
from fractions import Fraction as F
from math import gcd,prod
from random import Random
from numerical import collapsed,reciprocal,public_reciprocal,draw
from word import jacobi
import json


def factor(n):
    ff={}
    for p in range(2,n+1):
        while n%p==0:ff[p]=ff.get(p,0)+1;n//=p
        if n==1:break
    return ff


funcs=[lambda x,m:x*(x-1)%m,lambda x,m:(x**3-x*x+7)%m,lambda x,m:pow(x*(x-1)+4,13,m)]


def run(n,k,rng):
    ff=factor(n);counts=Counter();signs=Counter();reflection=Counter()
    a=next((j for j in range(2,n) if jacobi(j*(j-1),n)==-1),None)
    for x in range(n):
        bad=[(p,e,x%(p**e)) for p,e in ff.items() if x%(p**e) not in (0,1)]
        assert collapsed(n,bad,funcs)==tuple(f(x,n) for f in funcs)
        counts['circuit_values']+=len(funcs)
        gs=gcd(x*(x-1),n);w=gs**(2*k)
        if a:
            y,D=reciprocal(n,a,bad)
            assert D==n//gs and y==public_reciprocal(n,a,x)
            signs[y,D,jacobi(x-a,n)==0]+=w*jacobi(x-a,n)
            counts['reciprocal_values']+=1
        if n%4==3:
            reflection[x*(x-1)%n,jacobi(2*x-1,n)==0]+=w*jacobi(2*x-1,n)
            counts['reflection_values']+=1
    assert not any(signs.values()) and not any(reflection.values())
    if len(ff)==2 and all(e==1 for e in ff.values()):
        for p in ff:
            w=[(p-1)**2 if t in (0,1) else 1 for t in range(p)]
            assert F(sum(w[2:]),sum(w))==F(p-2,p*(2*p-3))
            counts['ramanujan_gates']+=1
        for _ in range(12):
            z=draw(n,a,funcs,k,rng,geometry='ramanujan')
            assert all(0<=v<n for v in z)
            if a:
                zz,D,j=draw(n,a,(),k,rng,geometry='ramanujan',mode='reciprocal')
                assert 0<=zz<n and n%D==0 and j in (-1,1)
    return {'n':n,'k':k,'a':a,'counts':dict(counts)}


rng=Random(202612130059)
print(json.dumps([run(n,k,rng) for n in (15,21,25,27,35,45,63,77,105,143) for k in (1,3)],indent=2,sort_keys=True))
