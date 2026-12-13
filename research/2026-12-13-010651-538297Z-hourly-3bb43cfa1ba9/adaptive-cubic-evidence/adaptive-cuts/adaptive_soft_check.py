from collections import Counter
from itertools import combinations
from math import gcd
from random import Random
import json
from flint import arb, fmpq, ctx


class Ticket:
    def __init__(self,seed):
        self.rng=Random(seed)
        self.bits=self.top=0

    def extend(self):
        self.bits+=32
        self.top=(self.top<<32)|self.rng.getrandbits(32)

    def bounds(self):
        return arb(fmpq(self.top,1<<self.bits)),arb(fmpq(self.top+1,1<<self.bits))


def known(n,p,r):
    q=n//p
    return sorted({(x+p*((y-x)*pow(p,-1,q)%q))%n for x in (r,-r) for y in (r,-r)})


def screen(n,r,k,D):
    choices=(0,(2*r)%n,(-2*r)%n)
    for shift in {0,k%n,(-k)%n}:
        for off in range(-D,D+1):
            h=(off-shift)%n
            if h in choices:continue
            for v,w in combinations(choices,2):
                if (h-v)*(h-w)%n==0:
                    g=gcd(n,h-v)
                    assert 1<g<n
                    return g
    return None


def real_average(n,theta,h,left,right):
    h%=n
    W=right-left
    if not h:
        return arb(2*theta).cos_pi()
    factor=arb(fmpq(W*h,n)).sin_pi()/(W*arb(fmpq(h,n)).sin_pi())
    angle=arb(2*theta+fmpq((left+right-1)*h,n))
    return factor*angle.cos_pi()


def prob(n,r,rs,K,i,sign):
    M=n*n
    low=(3*(r*r-1)*pow(2,-1,n))%n
    phase={s:((3*s-s**3)*pow(2,-1,M)+low*s)%M for s in rs}
    k=(i*i+107*i+31)%n
    phi=fmpq(11*i,n)
    left,right=i*n//K,(i+1)*n//K
    # f(t)=1 + 1/2 sum cos of all six known pairs, or just the public pair
    # in the comparison baseline. W=(1+sign*cos)/2, accept fW/4.
    v=1+sign*real_average(n,phi,k,left,right)
    for x,y in combinations(rs,2):
        h=x-y
        theta=fmpq(phase[x]-phase[y],M)
        v+=real_average(n,theta,h,left,right)/2
        v+=sign*(real_average(n,theta+phi,h+k,left,right)+real_average(n,theta-phi,h-k,left,right))/4
    return v/8


def decision(n,r,K,i,sign,seed,stats,oracle=None):
    ticket=Ticket(seed)
    D=2*K
    k=(i*i+107*i+31)%n
    repair=oracle
    while True:
        if repair is None:
            g=screen(n,r,k,D)
            if g: repair=known(n,g,r)
        ticket.extend()
        with ctx.workprec(4*n.bit_length()+ticket.bits+48):
            lo,hi=ticket.bounds()
            val=prob(n,r,repair if repair else [r,(-r)%n],K,i,sign)
            length=(i+1)*n//K-i*n//K
            err=arb(0) if repair else arb(fmpq(5*n,16*length*D))
            if hi<val-err or lo>val+err:
                stats['factor' if repair else 'clear']+=1
                return bool(hi<val-err)
        if repair is None: D=min(2*D,n//2)


def main():
    n=1009*1013
    rs=known(n,1009,1)
    rng=Random(500173)
    records=[]
    for K in (4,32,128):
        stats=Counter()
        labels=[]
        while len(labels)<16:
            j=rng.randrange(n)
            i=((j+1)*K-1)//n
            sign=rng.choice([-1,1])
            seed=rng.getrandbits(128)
            accept=decision(n,1,K,i,sign,seed,stats)
            assert accept==decision(n,1,K,i,sign,seed,Counter(),oracle=rs)
            if accept:labels.append([i,sign])
        records.append(dict(K=K,labels=labels,counters=dict(stats)))
    carries=0
    for n in (35,77,143):
        for j in range(n):
            x,y=(j+5)%n,(2*j+11)%n
            assert int(y<x)*n==(y-x)%n-y+x
            carries+=1
    print(json.dumps(dict(records=records,carry_checks=carries),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
