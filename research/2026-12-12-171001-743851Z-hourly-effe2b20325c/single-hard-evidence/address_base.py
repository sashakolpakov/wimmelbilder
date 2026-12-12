"""Exact sampler and independent arithmetic grader. Run with python-flint."""
from bisect import bisect_right
from fractions import Fraction as F
from math import gcd, isqrt
from random import Random
from collections import Counter
import json
from flint import fmpz


def sample_pad(n, rng):
    while True:
        c = rng.randrange(n**3, 2*n**3+1)
        if fmpz(c).is_prime():
            return c


class Ticket:
    def __init__(self,seed,bits):
        self.rng=Random(seed)
        self.k=self.rng.getrandbits(bits)
        self.d=1<<bits

    def refine(self):
        self.k=2*self.k+self.rng.getrandbits(1)
        self.d*=2

    def cell(self,cut):
        while self.k*cut.denominator < cut.numerator*self.d < (self.k+1)*cut.denominator:
            self.refine()
        return self.k*cut.denominator >= cut.numerator*self.d

    def floor(self,q):
        while self.k*q//self.d != ((self.k+1)*q-1)//self.d:
            self.refine()
        return self.k*q//self.d

    def clear(self,cuts,radius):
        lo,hi=F(self.k,self.d),F(self.k+1,self.d)
        return all(min(abs(lo-t),abs(hi-t))>radius and not lo<=t<=hi for t in cuts)


def least(n):
    return next(i for i in range(2,isqrt(n)+1) if n%i==0)


def native_count(w,s):
    return s+w if w<0 else s-1-w


def inverse_direct(n,c,r,p,psi):
    s=(p-1)//2
    pinv=pow(p,-1,c)
    sites=sorted((((r-2*w)*pinv)%c,w) for w in range(1-s,s-1))
    total=0
    for v,w in sites:
        total+=native_count(w,s)
        if not psi.cell(F(total,s*(s-1))):
            return v,w
    raise AssertionError


def bank_at(theta,r,c,rows):
    return [int(bins*((theta+F(b*r,c))%1)) for b,bins in rows]


def sample(n,c,r,rows,cuts,seeds):
    count=len(cuts)+sum(z for _,z in rows)
    bits=(32*n*(count+1)).bit_length()
    u,psi=[Ticket(seed,bits) for seed in seeds]
    translated={(F(i,z)-F(b*r,c))%1 for b,z in rows for i in range(z)}
    # Also test the periodic copy of each translated boundary above and below [0,1].
    bounds={b+d for b in translated for d in (-1,0,1)}
    ref=bank_at(F(u.k,u.d),r,c,rows)
    reason='bank' if not u.clear(bounds,F(1,isqrt(n))) else None
    work=0
    H,old=1,0
    while reason is None:
        if any(n%d==0 for d in range(max(2,old+1),min(H,isqrt(n))+1)):
            reason='trial'
            break
        # The product tests every gcd (including gcd=n) with one batched gcd.
        guard=1
        for z in range(1,H+1):
            b=(c*z)%n
            for h in range(old//z+1,H//z+1):
                guard=(guard*((b-2*h)*(b+2*h)%n))%n
                work+=2
        if gcd(guard,n)>1:
            reason='alias'
            break
        if psi.clear(cuts,F(128*(n.bit_length()+1),H)):
            return (ref,sum(psi.cell(t) for t in cuts)),'clear',work
        old,H=H,2*H
    p=least(n)
    q=n//p
    v,w=inverse_direct(n,c,r,p,psi)
    theta=(u.floor(q)+F((p*v+2*w)%(p*c),p*c))/q
    return (bank_at(theta,r,c,rows),bisect_right(cuts,F(v,c))),reason,work


def moments(n,m,a,b):
    """Sums f_i, i*f_i, f_i^2 for f_i=floor((a*i+b)/m)."""
    if n==0:
        return 0,0,0
    A,r=divmod(a,m)
    B,s=divmod(b,m)
    i1=n*(n-1)//2
    i2=i1*(2*n-1)//3
    y=(r*(n-1)+s)//m
    g=ig=gg=0
    if y:
        U,T,U2=moments(y,r,m,m-s+r-1)
        g=n*y-U
        ig=y*i1-(U2-U)//2
        gg=n*y*y-2*T-U
    return A*i1+B*n+g,A*i2+B*i1+ig,A*A*i2+2*A*B*i1+B*B*n+2*A*ig+2*B*g+gg


def count_below(n,c,r,p,t):
    s=(p-1)//2
    pinv=pow(p,-1,c)
    a=-2*pinv
    b=pinv*r
    out=0
    for w0,span,value,slope in ((1-s,s-1,1,1),(0,s-1,s-1,-1)):
        b0=b+a*w0
        f,fi,_=moments(span,c,a,b0)
        g,gi,_=moments(span,c,a,b0-t)
        out+=value*(f-g)+slope*(fi-gi)
    return out


def grade(n,c,r,p,rows,cuts,seeds):
    s=(p-1)//2
    q=n//p
    bits=(32*n*(1+len(cuts)+sum(z for _,z in rows))).bit_length()
    u,psi=[Ticket(seed,bits) for seed in seeds]
    lo,hi=0,c-1
    while lo<hi:
        mid=(lo+hi)//2
        if psi.cell(F(count_below(n,c,r,p,mid+1),s*(s-1))):
            lo=mid+1
        else:
            hi=mid
    v=lo
    w=((r-p*v)*pow(2,-1,c))%c
    if w>s-2:
        w-=c
    assert 1-s<=w<=s-2
    theta=(u.floor(q)+F((p*v+2*w)%(p*c),p*c))/q
    return bank_at(theta,r,c,rows),bisect_right(cuts,F(v,c))


def run():
    rng=Random(18812026)
    checks=0
    for _ in range(400):
        length=rng.randrange(1,15)
        m=rng.randrange(1,30)
        a,b=[rng.randrange(-80,81) for _ in range(2)]
        f=[(a*i+b)//m for i in range(length)]
        assert moments(length,m,a,b)==(sum(f),sum(i*x for i,x in enumerate(f)),sum(x*x for x in f))
    results=[]
    for n in (25,35,49,77,125,143,245,385,1009*1013):
        p=least(n)
        s=(p-1)//2
        q=n//p
        c=sample_pad(n,rng)
        reasons=Counter()
        atoms=0
        for rep in range(12):
            r=rng.randrange(c)
            rows=[(1,3),(-2,5),(1<<n.bit_length(),4)]
            cuts=[F(1,7),F(1,2),F(17,19)]
            seeds=[rng.getrandbits(128) for _ in range(2)]
            result,why,_=sample(n,c,r,rows,cuts,seeds)
            assert result==grade(n,c,r,p,rows,cuts,seeds)
            reasons[why]+=1
            if p<100:
                for w in range(1-s,s-1):
                    v=(pow(p,-1,c)*(r-2*w))%c
                    j0=((2*w-r)*pow(c,-1,p))%p
                    dist=abs((F(v,c)-F(j0,p)+F(1,2))%1-F(1,2))
                    assert dist < F(2,p)
                    assert count_below(n,c,r,p,v+1)-count_below(n,c,r,p,v)==native_count(w,s)
                    for j in range(q):
                        a=p*(v+c*j)+2*w
                        assert a%c==r and bank_at(F(a,n*c),r,c,rows)==[z*(((1+n*b)*a)%(n*c))//(n*c) for b,z in rows]
                        atoms+=1
                    checks+=1
        results.append(dict(n=str(n),pad=str(c),calls=dict(reasons),windings=atoms))
    # A separate trillion-scale native fixture. Two further retained tickets with different banks.
    p=1000003
    n=p*1000033
    c=sample_pad(n,rng)
    r=rng.randrange(c)
    stats=[]
    for rows,cuts,seeds in (([(0,2)],[F(1,2)],[231,91]), ([(1,3),(-7,5)],[F(1,2)],[1017,910])):
        result,why,pairs=sample(n,c,r,rows,cuts,seeds)
        assert result==grade(n,c,r,p,rows,cuts,seeds)
        stats.append([why,pairs])
    results.append(dict(n=str(n),pad=str(c),medium=stats))
    # Use exact known endpoints to grade the branches actually exercised at 239 bits.
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    c=sample_pad(n,rng)
    r=rng.randrange(c)
    rows=[(1,3),(-17,4),(1<<300,5)]
    cuts=[F(1,2)]
    seeds=[171717,454545]
    result,why,pairs=sample(n,c,r,rows,cuts,seeds)
    assert result==grade(n,c,r,p,rows,cuts,seeds)
    results.append(dict(n=str(n),bits=n.bit_length(),pad=str(c),reason=why,signed_pairs=pairs))
    # Count nonzero-C residue hits exactly for small primes, at levels below p.
    alias=[]
    for p in (101,211,509):
        for H in (2,4,8,16):
            hits={((2*h)*pow(z,-1,p))%p for z in range(1,H+1) for j in range(1,H//z+1) for h in (-j,j)}
            total=2*sum(H//z for z in range(1,H+1))
            assert len(hits)<=total
            alias.append((p,H,len(hits),total))
    return dict(fixtures=results,offset_grades=checks,moment_checks=400,ambient_classes=alias)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
