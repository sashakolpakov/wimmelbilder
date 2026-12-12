"""Prime-specified grades of cancellation after CM specialization."""
from collections import Counter
from itertools import combinations
import json

primes=(5,11,13,17,19,23,29,31,37,41,43)


class Ring:
    def __init__(self,m):
        self.m=m
        self.one=(1,0)
        self.zero=(0,0)

    def add(self,a,b):
        return tuple((x+y)%self.m for x,y in zip(a,b))

    def scale(self,a,k):
        return tuple(k*x%self.m for x in a)

    def mul(self,a,b):
        x,y=a
        u,v=b
        return ((x*u-16*y*v)%self.m,(x*v+y*u+y*v)%self.m)

    def power(self,a,k):
        v=self.one
        while k:
            if k&1:
                v=self.mul(v,a)
            a=self.mul(a,a)
            k//=2
        return v

    def dualmul(self,a,b):
        return (self.mul(a[0],b[0]),self.add(self.mul(a[0],b[1]),self.mul(a[1],b[0])))

    def dualadd(self,a,b):
        return (self.add(a[0],b[0]),self.add(a[1],b[1]))


def binomjet(R,m,z):
    vp=R.one
    dp=R.zero
    v=d=R.zero
    c=1
    for j in range(m+1):
        v=R.add(v,R.scale(vp,c*c))
        d=R.add(d,R.scale(dp,c*c))
        dp=R.add(R.mul(dp,z),vp)
        vp=R.mul(vp,z)
        if j<m:
            c=c*(m-j)//(j+1)
    return v,d


def geomjet(R,m,z):
    unit=(R.one,R.zero)
    zero=(R.zero,R.zero)
    one_minus=R.add(R.one,R.scale(z,-1))
    T=(R.scale(R.add(R.one,z),2),(2,0))
    negD=(R.scale(R.mul(one_minus,one_minus),-1),R.scale(one_minus,2))
    base=(T,negD,unit,zero)
    cur=(unit,zero,zero,unit)
    def mult(a,b):
        return tuple(R.dualadd(R.dualmul(a[i*2],b[j]),R.dualmul(a[i*2+1],b[2+j]))
                     for i in range(2) for j in range(2))
    while m:
        if m&1:
            cur=mult(cur,base)
        base=mult(base,base)
        m//=2
    return cur[0]


def places(r):
    m=r*r
    roots=[a for a in range(r) if (a*a-a+16)%r==0]
    if roots:
        return [(next(i for i in range(a,m,r) if (i*i-i+16)%m==0),0) for a in roots]
    return [(0,1)]


def classify(r,raw,target):
    R=Ring(r)
    v,d=(R.scale(a,1) for a in raw)
    if v==R.zero and d==R.zero:
        return "indeterminate"
    if d!=R.zero and v==R.mul(target,d):
        return "correct"
    return "wrong"


def main():
    stats=Counter()
    witnesses={}
    for p,q in combinations(primes,2):
        n=p*q
        for r,other in ((p,q),(q,p)):
            R=Ring(r*r)
            r0=Ring(r)
            split=pow((-7)%r,(r-1)//2,r)==1
            typ="split" if split else "inert"
            for z in places(r):
                target=R.scale(R.add(R.one,R.scale(z,-2)),4*pow(3,-1,r)) if split else R.zero
                target=r0.scale(target,1)
                orig=binomjet(R,(r-1)//2,z)
                assert classify(r,orig,target)=="correct",(r,z,orig,target)
                stats["native "+typ]+=1
                raw=binomjet(R,(n-1)//2,z)
                other_raw=binomjet(R,(other-1)//2,R.power(z,r))
                reduced=(r0.mul(orig[0],other_raw[0]),r0.mul(orig[1],other_raw[0]))
                assert tuple(r0.scale(a,1) for a in raw)==reduced
                branch=classify(r,raw,target)
                assert branch!="wrong"
                stats["literal "+typ+" "+branch]+=1
                if branch=="indeterminate":
                    assert all(u%r==0 for a in raw for u in a)
                    divided=tuple(tuple(u//r for u in a) for a in raw)
                    repair=classify(r,divided,target)
                    stats["one-digit "+typ+" "+repair]+=1
                    if repair!="correct":
                        witnesses.setdefault("one-digit "+typ+" "+repair,
                                  dict(n=n,r=r,lift=z,raw=raw,divided=divided,target=target))
                surrogate=geomjet(R,(n-1)//2,z)
                test=classify(r,surrogate,target)
                stats["rational substitution "+typ+" "+test]+=1
                if test=="wrong":
                    witnesses.setdefault("rational "+typ,
                                dict(n=n,r=r,lift=z,jet=surrogate,target=target))
                s=R.scale(R.add(z,(4,0)),-pow(3,-1,r*r))
                uu=R.add(R.one,s)
                assert R.mul(s,s)==z and R.add(R.one,R.scale(s,-1))==R.power(uu,3)
    print(json.dumps(dict(counts=stats,examples=witnesses),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
