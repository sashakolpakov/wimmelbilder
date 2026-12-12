"""Known-field controls for projective native Deuring values."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, isqrt
import json

from flint import nmod_poly


def primes(lo, hi):
    return [p for p in range(lo, hi+1) if all(p % d for d in range(2, isqrt(p)+1))]


def char(z, p):
    v = pow(z % p, (p-1)//2, p)
    return -1 if v == p-1 else v


class Quad:
    """Elements a+bT with T²=x+yT, including split residue rings."""
    def __init__(self, p, x, y):
        self.p, self.x, self.y = p, x, y

    def add(self, v, w):
        return tuple((a+b) % self.p for a,b in zip(v,w))

    def mul(self, v, w):
        a,b=v; c,d=w
        return ((a*c+self.x*b*d) % self.p, (a*d+b*c+self.y*b*d) % self.p)

    def scale(self, v, x):
        return tuple(a*x % self.p for a in v)

    def unit(self,v):
        a,b=v
        return (a*a+a*b*self.y-b*b*self.x) % self.p != 0

    def power(self,v,j):
        out=(1,0)
        while j:
            if j&1:
                out=self.mul(out,v)
            v=self.mul(v,v)
            j//=2
        return out


@lru_cache(None)
def dcoeff(m,p):
    l=[1]
    b=1
    for j in range(m):
        b=b*(m-j)//(j+1)
        l.append(b*b%p)
    return l


def jet(r,m,z):
    a=d=(0,0)
    for c in reversed(dcoeff(m,r.p)):
        d=r.add(r.mul(d,z),a)
        a=r.add(r.mul(a,z),(c,0))
    return a,d


def fixture(p, disc):
    if disc == -7:
        r=Quad(p,-4,-3)
        z=r.mul((0,1),(0,1))
        k=(12%p,8%p)
    elif disc == -8:
        r=Quad(p,2,0)
        z=(3%p,-2%p); k=(-8%p,4%p)
    else:
        r=Quad(p,-1,0)
        z=(-1%p,0); k=(4%p,0)
    return r,z,k if char(disc,p)==1 else (0,0)


def landen(p):
    x=nmod_poly([0,1],p); d=p//2
    left=nmod_poly(dcoeff(d,p),p)(x*x)
    right=nmod_poly([],p)
    for j,c in enumerate(dcoeff(d,p)):
        right += c*pow(4,j,p)*x**j*(1+x)**(2*(d-j))
    assert left==right


def local_primes():
    counts=Counter()
    for p in primes(5,251):
        landen(p); counts["polynomial Landen identities"]+=1
        if p==7:
            continue
        for disc in (-7,-8,-4):
            r,z,expected=fixture(p,disc)
            a,d=jet(r,p//2,z)
            assert r.unit(d) and r.mul(d,expected)==a
            counts[f"{disc} character {char(disc,p)}"]+=1
        r=Quad(p,-1,0); i=(0,1); mi=(0,p-1)
        a,d=jet(r,p//2,i); b,e=jet(r,p//2,mi)
        # 2i(H'(i)H(-i) - H(i)H'(-i)) = -H(i)H(-i).
        v=r.add(r.mul(d,b),r.scale(r.mul(a,e),-1))
        assert r.add(r.mul((0,2),v),r.mul(a,b))==(0,0)
        counts["i ordinary" if r.unit(a) else "i supersingular"]+=1
    return dict(counts)


def raw_cases():
    stats=Counter(); examples={}
    ps=[p for p in primes(5,43) if p!=7]
    configs=[(a*b,(a,b)) for a,b in combinations(ps,2)]+[(11**2,(11,)),(5*11*13,(5,11,13))]
    for n,bases in configs:
        for p in bases:
            for disc in (-7,-8,-4):
                r,z,_=fixture(p,disc)
                a,d=jet(r,n//2,z)
                h,v=jet(r,p//2,z)
                cofactor=r.power(jet(r,(n//p)//2,z)[0],p)
                assert (a,d)==(r.mul(h,cofactor),r.mul(v,cofactor))
                mode="unit" if r.unit(cofactor) else "all zero" if cofactor==(0,0) else "nonzero zero divisor"
                if mode=="all zero":
                    assert a==d==(0,0)
                stats[mode]+=1
                examples.setdefault(mode,dict(n=n,p=p,disc=disc,raw=[a,d],common=cofactor))
    old={}
    for p in (5,7):
        r,z,expected=fixture(p,-4)
        old[p]=dict(raw=jet(r,17,z),reduced=expected)
    assert old[5]["raw"]==((0,0),(0,0)) and old[5]["reduced"]==(4,0)
    assert old[7]["raw"][0]==(0,0) and old[7]["raw"][1]!=(0,0)
    return dict(moduli=len(configs),cofactor_counts=dict(stats),examples=examples,historical=old)


def extra_checks():
    traces=[]
    for a,p,z,want in [(-1,5,2,-2),(-1,13,5,-2),(2,7,3,4),(2,17,6,6)]:
        t=-sum(char(x*(x-1)*(x-z),p) for x in range(p))
        assert z*z%p==a%p and t==want!=0
        traces.append([a,p,z,t,t*t-4*p])
    norm_checks=[]
    for p in primes(7,79):
        if gcd(p,30)>1:
            continue
        x=nmod_poly([0,1],p)
        T=256*(1-x+x*x)**3
        B=x*x*(1-x)**2
        G=T*T+191025*T*B-121287375*B*B
        H=nmod_poly(dcoeff(p//2,p),p)
        common=G.gcd(H).degree()
        repeated=G.gcd(G.derivative()).degree()
        assert (common>0)==(char(-15,p)==-1)
        if common:
            assert (G % G.gcd(H))==0
            g=G
            while g.degree()>0:
                d=g.gcd(H); assert d.degree()>0
                g=g//d
        norm_checks.append([p,char(-15,p),common,repeated])
    return dict(trace_witnesses=traces,cm15_class_fibers=norm_checks)


print(json.dumps(dict(local=local_primes(),raw=raw_cases(),extra=extra_checks()),indent=2,sort_keys=True))
