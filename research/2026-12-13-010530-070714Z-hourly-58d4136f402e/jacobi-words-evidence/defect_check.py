from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd,prod
from random import Random
import json
from word import jacobi
from defects import layers,draw_invariants,mark


def factor(n):
    out={}
    for p in range(2,n+1):
        if n%p:continue
        e=0
        while n%p==0:n//=p;e+=1
        out[p]=e
        if n==1:break
    return out


def canonical_crt(coords):
    n=prod(d for _,d in coords)
    return sum(x*(n//d)*pow(n//d,-1,d) for x,d in coords)%n


def transformed(x,a,ff):
    c=a*(a-1)
    out=[]
    for p,e in ff.items():
        d=p**e;y=x-a
        nx=(a+c*pow(y,-1,d))%d if y%p else x%d
        out.append((nx,d))
    return canonical_crt(out)


def run(n,k,rng):
    a=next((t for t in range(2,n) if jacobi(t*(t-1),n)==-1),None)
    if a is None:return {'n':n,'k':k,'no_center':True}
    c=a*(a-1);ff=factor(n)
    bs=[b for b in range(13) if gcd(1-2*a+b,n)==1][:4]
    law=Counter();direction=Counter();patterns=Counter();defs=Counter();subsets={}
    for p,e in ff.items():
        d=p**e
        literal=Counter()
        for x in range(d):
            v=gcd(x*(x-1),d);literal[v]+=v**(2*k)
            for b in bs:
                if x in (0,1):
                    assert jacobi(mark(c,b,x-a),d)==jacobi(1-2*a+b,d)
        ws=layers(p,e,k)
        assert [literal[p**v] for v in range(e+1)]==ws
        total=sum(ws);delta=F(sum(ws[:-1]),total);assert 0<delta<F(1,p)
        subsets[p]=delta
    for x in range(n):
        D=n//gcd(x*(x-1),n);w=(n//D)**(2*k)
        xx=transformed(x,a,ff)
        assert transformed(xx,a,ff)==x and gcd(x*(x-1),n)==gcd(xx*(xx-1),n)
        signs=tuple(jacobi(mark(c,b,x-a),n) for b in bs)
        assert signs==tuple(jacobi(mark(c,b,xx-a),n) for b in bs)
        orientation=jacobi(x-a,n)
        assert jacobi(xx-a,n)==-orientation
        out=(D,signs,orientation==0)
        law[out]+=w;direction[out]+=w*orientation
        defect=tuple(p for p,e in ff.items() if x%(p**e) not in (0,1))
        defs[defect]+=w
        shadow=n//prod(p**ff[p] for p in defect)
        for val,b in zip(signs,bs):
            ref=jacobi(1-2*a+b,shadow)
            for p in defect:ref*=jacobi(mark(c,b,x-a),p**ff[p])
            assert val==ref
    assert all(count==0 for count in direction.values())
    total=sum(law.values())
    for flags in product((False,True),repeat=len(ff)):
        subset=tuple(p for p,z in zip(ff,flags) if z)
        prob=prod(subsets[p] if f else 1-subsets[p] for p,f in zip(ff,flags))
        assert F(defs[subset],total)==prob
    count=Counter()
    for _ in range(32):
        D,word,j,gate=draw_invariants(n,a,bs,k,rng)
        assert D and n%D==0 and j in (-1,1) and all(v in (-1,1) for v in word)
        count["nontrivial_gate"]+=gate>1
        count["nontrivial_cofactor"]+=D>1
    return {'n':n,'k':k,'sites':n,'strata':len(law),'subsets':len(defs),
            'recorded':dict(count)}


rng=Random(202612130055)
bench=[run(n,k,rng) for n in (15,21,27,35,45,55,63,75,77,105,143,225) for k in (1,2,3)]
n=(2**31-1)*(2**61-1)
a=next(t for t in range(2,100) if jacobi(t*(t-1),n)==-1)
bs=[b for b in range(13) if gcd(1-2*a+b,n)==1][:4]
large=Counter()
for _ in range(64):
    D,word,j,gate=draw_invariants(n,a,bs,1,rng)
    large['gates']+=gate>1;large['defects']+=D>1
    if D==1:assert word==tuple(jacobi(1-2*a+b,n) for b in bs)
print(json.dumps({'small':bench,'large':{'n':n,'a':a,'b':bs,'draws':64,**large}},
                 sort_keys=True,indent=2))
