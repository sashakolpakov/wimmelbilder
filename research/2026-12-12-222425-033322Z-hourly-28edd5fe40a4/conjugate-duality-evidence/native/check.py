"""Complete small known-field survey of trace bounds for conjugate isogenies."""
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import re


class Extension:
    def __init__(self,p):
        self.p=p
        self.Q=p*p
        self.nu=next(v for v in range(2,p) if pow(v,(p-1)//2,p)==p-1)
        self.squares=Counter(self.mul(y,y) for y in range(self.Q))
        self.cubes=[self.mul(x,self.mul(x,x)) for x in range(self.Q)]

    def add(self,x,y):
        p=self.p
        return (x%p+y%p)%p + p*((x//p+y//p)%p)

    def scale(self,x,k):
        p=self.p
        return (k*x)%p+p*((k*(x//p))%p)

    def mul(self,x,y):
        p=self.p
        a,b=x%p,x//p
        c,d=y%p,y//p
        return (a*c+self.nu*b*d)%p+p*((a*d+b*c)%p)

    def power(self,x,k):
        acc=1
        while k:
            if k&1:
                acc=self.mul(acc,x)
            x=self.mul(x,x)
            k//=2
        return acc

    def conj(self,x):
        return x%self.p+self.p*(-(x//self.p)%self.p)

    def jvalue(self,a,b):
        head=self.scale(self.mul(a,self.mul(a,a)),4)
        disc=self.add(head,self.scale(self.mul(b,b),27))
        assert disc
        return self.scale(self.mul(head,self.power(disc,self.Q-2)),1728)

    def model(self,j):
        p=self.p
        if not j:
            return 0,1
        if j==1728%p:
            return 1,0
        k=self.mul(j,self.power(self.add(j,-1728%p),self.Q-2))
        return self.scale(k,-3),self.scale(k,-2)

    def trace(self,a,b):
        return self.Q-sum(self.squares[self.add(c,self.add(self.mul(a,x),b))]
                          for x,c in enumerate(self.cubes))


ROOT=Path(__file__).resolve().parent
PINS={2:"5cc1f074cbd56c2d232bd317f72c724b5161bce9c9ffda3bc167c9c0e0ec3dc0",
      3:"62bf6ccf9993ce2cfebc0bcc84470bef8221e2fa3e5356dec0a16f671eec21a8",
      5:"e39aeeb68bb5e1ec452dc26b62169b5ed51bc813239568eadc218ba5aaf358a4"}


def tables():
    out={}
    for level,pin in PINS.items():
        data=(ROOT/"coefficients"/f"phi_j_{level}.txt").read_bytes()
        assert sha256(data).hexdigest()==pin
        terms=[]
        for line in data.decode().splitlines():
            i,j,c=map(int,re.fullmatch(r"\[(\d+),(\d+)\]\s+(-?\d+)",line).groups())
            terms.append((i,j,c))
            if i!=j:
                terms.append((j,i,c))
        out[level]=terms
    return out


def phi(f,terms,x,y):
    degree=max(i for i,j,c in terms)
    a=[1]
    b=[1]
    for _ in range(degree):
        a.append(f.mul(a[-1],x))
        b.append(f.mul(b[-1],y))
    val=0
    for i,j,c in terms:
        val=f.add(val,f.scale(f.mul(a[i],b[j]),c))
    return val


def sf(n):
    d=2
    while d*d<=n:
        while n%(d*d)==0:
            n//=d*d
        d+=1
    return n


def count_group(counts,key,nonbase):
    counts[key]+=1
    if nonbase:
        counts["nonbase: "+key]+=1


def census(f,tabs):
    c=Counter()
    levels={l:Counter() for l in tabs}
    for j in range(f.Q):
        a,b=f.model(j)
        assert f.jvalue(a,b)==j
        T=f.trace(a,b)
        assert T==f.trace(f.conj(a),f.conj(b))
        nonbase=j!=f.conj(j)
        count_group(c,"all j",nonbase)
        if T%f.p==0:
            count_group(c,"supersingular",nonbase)
            continue
        count_group(c,"ordinary",nonbase)
        D1,D2=2*f.p+T,2*f.p-T
        s1,s2=sf(D1),sf(D2)
        low=min(s1,s2)
        sharp=min(4*s1,4*s2,s1+s2)
        small_trace=abs(T)<f.p
        squarefree=(s1,s2)==(D1,D2)
        if small_trace:
            count_group(c,"abs trace below p",nonbase)
        if squarefree:
            count_group(c,"both eigen norms squarefree",nonbase)
        cert=small_trace and squarefree
        if cert:
            count_group(c,"squarefree primitive degree-p certificate",nonbase)
            pts={(u,v) for u,v in product(range(-4,5),repeat=2)
                 if (u-v)%2==0 and D1*u*u+D2*v*v<=4*f.p}
            assert pts=={(0,0),(-1,-1),(-1,1),(1,-1),(1,1)}
        for l,rows in tabs.items():
            if l==f.p:
                count_group(levels[l],"native characteristic skipped",nonbase)
                continue
            hit=phi(f,rows,j,f.conj(j))==0
            label="hit" if hit else "miss"
            count_group(levels[l],label,nonbase)
            if 4*l<low:
                count_group(levels[l],"excluded by weaker trace bound",nonbase)
                assert not hit
            if 4*l<sharp:
                count_group(levels[l],"excluded by sharper trace bound",nonbase)
                assert not hit
            else:
                count_group(levels[l],"admitted "+label,nonbase)
            if cert and l<f.p:
                count_group(levels[l],"below certified degree p",nonbase)
                assert not hit
    return {"classification":dict(c),"modular_tests":{l:dict(k) for l,k in levels.items()}}


def fixtures(tabs):
    f=Extension(11)
    a,b=1,3+4*11
    j=f.jvalue(a,b)
    j2=f.conj(j)
    T=f.trace(a,b)
    assert (f.nu,j,j2,T)==(2,99,22,-15)
    mid=[z for z in range(f.Q) if phi(f,tabs[5],j,z)==phi(f,tabs[5],z,j2)==0]
    assert mid and 5*f.p+2*T==25
    f2=Extension(17)
    js=[z for z in range(f2.Q)
        if f2.add(f2.mul(z,z),f2.add(f2.scale(z,191025),-121287375%17))==0]
    assert len(js)==2 and js[0]!=js[1] and f2.conj(js[0])==js[1]
    T2=f2.trace(*f2.model(js[0]))
    assert phi(f2,tabs[2],*js)==0 and abs(T2)==14
    return {"degree25":{"p":11,"models":[[a,b],[f.conj(a),f.conj(b)]],
                        "j_pair":[j,j2],"T":T,"eigen_norms":[22+T,22-T],
                        "two_step_level5_intermediates":mid,"degree_F_plus_2V":25},
            "degree2":{"p":17,"j_pair":js,"T":T2,"phi2":0,
                       "eigen_norms":[34+T2,34-T2],
                       "squarefree_parts":[sf(34+T2),sf(34-T2)]}}


def main():
    tabs=tables()
    fields={p:census(Extension(p),tabs) for p in (5,7,11,13,17,19,23)}
    totals=Counter()
    levels=Counter()
    for row in fields.values():
        totals.update(row["classification"])
        for item in row["modular_tests"].values():
            levels.update(item)
    print(json.dumps(dict(known_field=True,totals=dict(totals),
                          degree_tests=dict(levels),fields=fields,
                          targeted=fixtures(tabs)),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
