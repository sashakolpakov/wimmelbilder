"""Exact signed word laws, reference native arithmetic and bounded-range examples."""
from collections import Counter
from fractions import Fraction as F
from itertools import product,combinations
from math import gcd,prod
from random import Random
import json
from word import jacobi,exponent,centers,template,draw,correction,totals


def factor(n):
    out={}
    for p in range(2,n+1):
        if n%p==0:
            e=0
            while n%p==0:
                e+=1;n//=p
            out[p]=e
        if n==1:break
    return out


def fullwords(n,x,fs):
    signs=[jacobi(x-a,n) for a,_,_ in fs]
    zeros=[i for i,v in enumerate(signs) if not v]
    count=2**len(zeros)
    for z in product((-1,1),repeat=len(zeros)):
        for i,v in zip(zeros,z):signs[i]=v
        yield tuple(signs),F(1,count)


def check_word(n,rng):
    g=next((j for j in range(2,n) if jacobi(j,n)==-1),None)
    if g is None:return {'n':n,'no_negative_tag':True}
    options={0:[],1:[]};exits=0;seen=set()
    for s in range(1,15):
        if gcd(s,n)>1:continue
        for e in (0,1):
            t=pow(g,e,n)*s*s%n
            if gcd(1-t,n)!=1:
                exits+=1
                continue
            a=pow(1-t,-1,n)
            if a not in seen:
                options[e].append((e,s));seen.add(a)
    feats=[]
    for j in range(max(len(x) for x in options.values())):
        for e in (1,0):
            if j<len(options[e]) and len(feats)<4:feats.append(options[e][j])
    fs=centers(n,g,feats)
    k=exponent(n)
    report={'n':n,'g':g,'features':len(feats),'invalid_centers':exits,'checks':[]}
    for trim in (False,True):
        if trim and len(factor(n))<2:continue
        roots=Counter();bad=Counter();allw=Counter()
        unit_negative_mean=0
        for x in range(2 if trim else 0,n):
            v=gcd(x*(x-1),n);w=v**(2*k)
            for word,mass in fullwords(n,x,fs):
                if v==n:roots[word]+=mass
                else:bad[word]+=mass*w
                allw[word]+=w*mass
            if feats:
                for a,odd,_ in fs:
                    if odd:
                        unit_negative_mean+=v*v*jacobi(x-a,n)
        assert unit_negative_mean==0
        rootc,off,total=totals(n,k,trim)
        assert sum(allw.values())==total and sum(roots.values())==rootc and sum(bad.values())==off
        modeled=Counter()
        for z in (1,-1):modeled[template(fs,z)]+=F(1,2)
        assert {s:m/rootc for s,m in roots.items()}==dict(modeled)
        for word,w in allw.items():
            ideal=F(w,total)
            early=F(n*n-1,n*n)*modeled[word]
            branch=F(1,n*n)*((1-F(n*n*off,total))*modeled[word]+F(n*n*bad[word],total))
            assert early+branch==ideal
        outs=Counter(draw(n,g,feats,trim,rng)[1] for _ in range(20))
        forced=[]
        class Forced:
            def __init__(self,coin):self.coin=coin
            def randrange(self,m):
                if self.coin is not None:
                    v=self.coin;self.coin=None;assert 0<=v<m;return v
                return rng.randrange(m)
        for coin in (0,total-1):
            _,branch=correction(n,fs,k,trim,Forced(coin))
            forced.append(branch)
        assert 'corrected_corner' in forced
        if off:assert 'off_shell' in forced
        report['checks'].append({'trim':trim,'words':len(allw),'corner_words':len(roots),
                'off_template_words':len(set(allw)-set(roots)),'draws':dict(outs),'forced':forced})
    return report


def semis():
    c=Counter()
    for n in range(3,161,2):
        ff=factor(n)
        if len(ff)!=2 or any(e!=1 for e in ff.values()):continue
        p,q=ff
        weights=[prod((r-1)**2 if x%r in (0,1) else 1 for r in ff) for x in range(n)]
        total=sum(weights);aa=[a for a in range(2,n) if gcd(a*(a-1),n)==1]
        for a in aa:
            t=(a-1)*pow(a,-1,n)%n
            num=sum(w*jacobi(x-a,n) for x,w in enumerate(weights))
            predicted=prod(r*(r-2)*(jacobi(-a,r)+jacobi(1-a,r)) for r in ff)
            assert num==predicted
            c['single_means']+=1
            if jacobi(t,n)==1:
                square=all(jacobi(t,r)==1 for r in ff)
                assert (abs(F(num,total))>F(1,4))==square
                c['positive_jacobi_classifications']+=1
        for a,b in combinations(aa,2):
            if gcd(a-b,n)!=1:continue
            num=sum(w*jacobi((x-a)*(x-b),n) for x,w in enumerate(weights))
            predicted=prod(-1+r*(r-2)*(jacobi(a*b,r)+jacobi((1-a)*(1-b),r)) for r in ff)
            assert num==predicted
            c['pair_means']+=1
    return c


rng=Random(202612130053)
print(json.dumps({'words':[check_word(n,rng) for n in (9,15,21,27,35,45,55,63,75,77,105,143)],
                  'semiprimes':semis()},sort_keys=True,indent=2))
