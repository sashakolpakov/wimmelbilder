"""Exact binary count sampler; native factors enter only the independent elliptic grader."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from random import Random
import json

from flint import arb, ctx


def shells(n, w, total):
    mode = ((n + 1) * w) // total
    out = [(mode, mode)]
    for direction, maximum in ((-1, mode), (1, n-mode)):
        low = 1
        while low <= maximum:
            high = min(2*low - 1, maximum)
            a,b=mode+direction*low,mode+direction*high
            out.append((min(a,b),max(a,b)))
            low *= 2
    return out


def draw_binomial(n, w, total, rng, stats):
    if n==0 or w==0:return 0
    if w==total:return n
    cells=shells(n,w,total)
    cache={}
    while True:
        lo,hi=rng.choice(cells)
        k=rng.randrange(lo,hi+1)
        stats["proposals"]+=1
        prefix=bits=0
        while True:
            prefix=(prefix<<32)+rng.getrandbits(32)
            bits+=32
            with ctx.workprec(4*(n.bit_length()+total.bit_length()+bits)+128):
                if bits not in cache:
                    logden=arb(total).log()
                    cache[bits]=(arb(n+1).lgamma(),arb(w).log()-logden,
                                 arb(total-w).log()-logden)
                norm,lp,lq=cache[bits]
                threshold=(arb(hi-lo+1).log()+norm-arb(k+1).lgamma()
                           -arb(n-k+1).lgamma()+k*lp+(n-k)*lq)
                upper=(arb(prefix+1)/(1<<bits)).log()
                if threshold>=upper:
                    return k
                if prefix and threshold<=(arb(prefix)/(1<<bits)).log():
                    break
            stats["refinements"]+=1


def multinomial(n,weights,rng,stats):
    remaining=n
    total=sum(weights)
    result=[]
    for weight in weights[:-1]:
        k=draw_binomial(remaining,weight,total,rng,stats)
        result.append(k)
        remaining-=k
        total-=weight
    return result+[remaining]


class Factor(Exception):
    pass


def status(value,n):
    g=gcd(value,n)
    if 1<g<n:
        raise Factor(g)
    return g==n


def add(P,Q,n):
    if P is None:return Q
    if Q is None:return P
    x,y=P;u,v=Q
    if status(u-x,n):
        if status(y+v,n):return None
        assert status(v-y,n)
        numerator,denominator=3*x*x-36,2*y
    else:
        numerator,denominator=v-y,u-x
    assert not status(denominator,n)
    slope=numerator*pow(denominator,-1,n)%n
    xx=(slope*slope-x-u)%n
    return xx,(slope*(x-xx)-y)%n


def multiply(k,P,n):
    if k<0:
        k=-k
        if P is not None:P=(P[0],-P[1]%n)
    out=None
    while k:
        if k&1:out=add(out,P,n)
        k//=2
        if k:P=add(P,P,n)
    return out


def group_sum(D,n):
    return add(multiply(D[1],(12%n,36%n),n),multiply(D[2],(0,0),n),n)


def main():
    cells=0
    for n in range(17):
        for w,total in ((1,5),(1,2),(4,5)):
            seen=set();mass=Fraction(0)
            grid=shells(n,w,total)
            for lo,hi in grid:
                for k in range(lo,hi+1):
                    assert k not in seen;seen.add(k)
                    honest=Fraction(comb(n,k)*w**k*(total-w)**(n-k),total**n)
                    coin=(hi-lo+1)*honest
                    assert 0<=coin<=1
                    mass+=coin/((hi-lo+1)*len(grid))
                    cells+=1
            assert len(seen)==n+1 and mass==Fraction(1,len(grid))
    degree=(1<<127)+1
    stats=Counter();rng=Random(314159)
    data=[multinomial(degree,(1,2,3),rng,stats) for _ in range(24)]
    assert all(sum(v)==degree and min(v)>=0 for v in data)
    cyclic=Counter();elliptic=Counter();native=Counter()
    for X,Y in combinations(data,2):
        D=[x-y for x,y in zip(X,Y)]
        g=gcd(D[1]+52*D[2],10403)
        if 1<g<10403:cyclic[g]+=1
        try:
            z=group_sum(D,4661)
            elliptic["joint identity" if z is None else "common affine"]+=1
        except Factor as exc:
            factor=exc.args[0]
            assert 1<factor<4661 and 4661%factor==0
            elliptic[str(factor)]+=1
        native[str((group_sum(D,59) is None,group_sum(D,79) is None))]+=1
    return dict(dyadic_cells=cells,degree_bits=degree.bit_length(),draws=len(data),
                first_count=data[0],random=stats,cyclic=cyclic,elliptic=elliptic,
                native_elliptic_identity_grade=native)


if __name__=='__main__':
    print(json.dumps(main(),indent=2,sort_keys=True))
