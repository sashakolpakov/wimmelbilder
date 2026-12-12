"""Exact reference executable; disclosed trial search/field enumeration, not fast asymptotics.

Only n, k and public random tickets enter HiddenPrimeWords. A field table is built
only after that instance's own gated search has found an actual divisor.
"""
from fractions import Fraction
from itertools import product
from math import isqrt,lcm
from random import SystemRandom


def gate(k,j):
    return min(Fraction(1),Fraction(k*(1<<k),1<<(j//2)))


def words(k):
    return list(product((-1,1),repeat=k))


def character_table(p):
    out=[-1]*p;out[0]=0
    for x in range(1,p):out[x*x%p]=1
    return out


def field_law(p,k):
    """Called only on an opened gate by the hidden-prime interface."""
    chi=character_table(p);labels=words(k)
    if k>=p:
        masses={v:Fraction(sum(__import__('functools').reduce(lambda a,b:a*b,
                    (1+v[i]*chi[(z-i)%p] for i in range(k)),1)
                    for z in range(p)),p*(1<<k)) for v in labels}
        return masses,'direct-small-prime'
    moments={0:p}
    for mask in range(1,1<<k):
        roots=[i for i in range(k) if mask>>i&1]
        if len(roots)%2==0:
            a=roots[0];total=0
            for z in range(p):
                value=1
                for b in roots[1:]:value=value*(1+(a-b)*z)%p
                total+=chi[value]
            moments[mask]=total-1
        else:
            total=0
            for z in range(p):
                value=1
                for a in roots:value=value*(z-a)%p
                total+=chi[value]
            moments[mask]=total
    masses={}
    for v in labels:
        total=0
        for mask,moment in moments.items():
            sign=1
            for i in range(k):
                if mask>>i&1:sign*=v[i]
            total+=sign*moment
        masses[v]=Fraction(total,p*(1<<k))
    assert sum(masses.values())==1 and min(masses.values())>=0
    return masses,'walsh'


def rational_weights(law):
    labels=list(law);den=lcm(*(x.denominator for x in law.values()))
    weights=[int(law[v]*den) for v in labels]
    assert sum(weights)==den and min(weights)>=0
    return labels,weights,den


def categorical(law,rng):
    labels,weights,total=rational_weights(law);ticket=rng.randrange(total)
    for label,weight in zip(labels,weights):
        if ticket<weight:return label
        ticket-=weight
    raise AssertionError('categorical partition')


class HiddenPrimeWords:
    def __init__(self,n,k):
        if n<9 or n%2==0 or k<1:raise ValueError('promise: odd composite n, positive k')
        self.n=n;self.k=k;self.J=isqrt(n).bit_length()-1
        self.D=1<<(self.J//2);self.cache={};self.field_builds=0

    def branch(self,ticket):
        if not 1<=ticket<=self.D:raise ValueError('ticket out of range')
        U=Fraction(ticket,self.D)
        j=max(j for j in range(self.J+1) if U<=gate(self.k,j))
        bound=(1<<(j+1))-1
        factor=None;divisions=0
        for d in range(3,bound+1,2):
            divisions+=1
            if self.n%d==0:
                factor=d;break
        uniform=Fraction(1,1<<self.k)
        if factor is None:
            return {v:uniform for v in words(self.k)},dict(opened=False,j=j,bound=bound,divisions=divisions)
        # The first divisor is prime because every smaller odd divisor was tested.
        p=factor;native_j=p.bit_length()-1;g=gate(self.k,native_j)
        assert U<=g
        key=(p,self.k)
        if key not in self.cache:
            self.cache[key]=field_law(p,self.k);self.field_builds+=1
        true,method=self.cache[key]
        residual={v:(mass-(1-g)*uniform)/g for v,mass in true.items()}
        assert min(residual.values())>=0 and sum(residual.values())==1
        return residual,dict(opened=True,p=p,g=g,j=j,bound=bound,divisions=divisions,method=method)

    def sample(self,rng=None):
        if rng is None:rng=SystemRandom()
        law,_=self.branch(1+rng.randrange(self.D))
        return categorical(law,rng)
