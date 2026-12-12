"""Exact rational-X conditional temporal labels; python-flint for primality."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from random import SystemRandom
from flint import fmpz


def ceil_fraction(x):
    return -((-x.numerator)//x.denominator)


def perfect_power_factor(n):
    for e in range(2,n.bit_length()+1):
        lo,hi=1,1<<((n.bit_length()+e-1)//e)
        while lo+1<hi:
            mid=(lo+hi)//2
            if mid**e<n:
                lo=mid
            else:
                hi=mid
        if hi**e==n:
            return hi
    return None


def exclusion_pass(n,E,a):
    """Return a valid exclusion, proper divisor, or inconclusive retry."""
    if E<=0 or E%2:
        raise ValueError('positive even exponent required')
    g=gcd(a,n)
    if 1<g<n:
        return 'factor',g
    if g==n:
        return 'retry',None
    g=gcd(pow(a,E,n)-1,n)
    if g==1:
        return 'exclude',None
    if g<n:
        return 'factor',g
    odd=E
    depth=0
    while odd%2==0:
        odd//=2
        depth+=1
    value=pow(a,odd,n)
    for _ in range(depth+1):
        g=gcd(value-1,n)
        if 1<g<n:
            return 'factor',g
        value=value*value%n
    return 'retry',None


def exclude(n,E,rng,stats):
    while True:
        stats['exclusion_passes']+=1
        kind,value=exclusion_pass(n,E,rng.randrange(n))
        if kind!='retry':
            stats[kind+'_pass_exits']+=1
            return kind,value
        stats['exclusion_retries']+=1


def grid_cdf(p,k,x,cuts):
    s=(p-1)//2
    if k==0:
        return [Fraction(1)]*(len(cuts)-1)
    g=gcd(s,k)
    r=s//g
    C=(k//g)*(s-1)
    start=ceil_fraction(-C*x)
    return [Fraction(ceil_fraction(r*b-C*x)-start,r) for b in cuts[1:]]


class Ticket:
    def __init__(self,rng):
        self.rng=rng
        self.prefix=0
        self.bits=0
    def extend(self,bits):
        if bits>self.bits:
            extra=bits-self.bits
            self.prefix=(self.prefix<<extra)+self.rng.getrandbits(extra)
            self.bits=bits
    def enclosure(self):
        return Fraction(self.prefix,1<<self.bits),Fraction(self.prefix+1,1<<self.bits)
    def select(self,cdf):
        while True:
            self.extend(max(8,2*self.bits))
            lo,hi=self.enclosure()
            previous=Fraction(0)
            for j,edge in enumerate(cdf):
                if previous<=lo and hi<=edge:
                    return j
                previous=edge


def sample(n,k,x,cuts,*,semiprime=False,rng=None):
    """Return (kind, value, ticket, stats); x/cuts are exact rational inputs."""
    rng=rng or SystemRandom()
    x=Fraction(x)
    cuts=tuple(map(Fraction,cuts))
    if n<5 or gcd(n,6)!=1 or not 0<=x<1:
        raise ValueError('n>=5 coprime to 6 and 0<=x<1 required')
    if cuts[0]!=0 or cuts[-1]!=1 or any(a>=b for a,b in zip(cuts,cuts[1:])):
        raise ValueError('strict canonical interval partition required')
    stats=Counter()
    if k==0 or len(cuts)==2:
        stats['public_constant']+=1
        return 'label',0,None,stats
    ticket=Ticket(rng)
    def finish(factor):
        if not semiprime:
            return 'factor',factor,ticket,stats
        p=min(factor,n//factor)
        if not (fmpz(p).is_prime() and fmpz(n//p).is_prime()):
            raise ValueError('semiprime promise failed on observed split')
        stats['factor_assisted_labels']+=1
        return 'label',ticket.select(grid_cdf(p,k,x,cuts)),ticket,stats
    if fmpz(n).is_prime():
        stats['prime_known_labels']+=1
        return 'label',ticket.select(grid_cdf(n,k,x,cuts)),ticket,stats
    factor=perfect_power_factor(n)
    if factor:
        stats['perfect_power_exits']+=1
        return finish(factor)
    R=isqrt(n)
    B=1
    tested=0
    K=len(cuts)-1
    while True:
        stats['max_stage']=max(stats['max_stage'],B)
        ticket.extend((8*K*B).bit_length()+2)
        lo,hi=ticket.enclosure()
        distance=min(max(lo-edge,edge-hi,Fraction(0)) for edge in cuts[1:-1])
        for t in range(tested+1,B+1):
            kind,factor=exclude(n,2*abs(k)*t,rng,stats)
            if kind=='factor':
                return finish(factor)
        tested=B
        if distance>Fraction(1,B):
            stats['certified_labels']+=1
            return 'label',ticket.select(cuts[1:]),ticket,stats
        if B>=R:
            raise AssertionError('the true grid order would have forced a factor')
        B=min(2*B,R)
