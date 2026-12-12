"""Exact full B conditioned on an integer class of A. A preserving pad m is coprime to n."""
from fractions import Fraction as F
from math import gcd, isqrt
from random import SystemRandom


def least_factor_trial(n):
    for d in range(5,isqrt(n)+1):
        if n%d==0:
            return d
    raise ValueError("expected a composite input")


def small_coin(rng, prob):
    return rng.randrange(prob.denominator) < prob.numerator


def sample(n,m,t,a,*,rng=None,lower=None,least_factor=least_factor_trial):
    if n<25 or gcd(n,6*m)!=1 or not (1<=t and 2*t<m and 0<=a<t and t%2):
        raise ValueError("invalid parameters")
    rng=rng or SystemRandom()
    if lower is not None and lower<=2*t+3:
        raise ValueError("public lower bound must exceed 2t+3")
    count=(m-1-a)//t+1
    m0=t*count
    p=None
    residual=False
    def rho(p):
        s=(p-1)//2
        return F(((s-1)%t)*(s%t),s*(s-1))
    if lower is not None:
        bound=min(F(1),F(4*(t-1)**2,(lower-1)*(lower-3)))
        if small_coin(rng,bound):
            p=least_factor(n)
            residual=small_coin(rng,rho(p)/bound)
    else:
        bits=n.bit_length()+8
        prefix=rng.getrandbits(bits)
        dividend=4*(t-1)**2*(1<<bits)
        for d in range(5,isqrt(n)+1):
            if d>2*t+3 and prefix*(d-1)*(d-3)>dividend:
                break
            if n%d:
                continue
            p=d
            s=(p-1)//2
            if p<=2*t+3:
                w=rng.randrange(s-1)-rng.randrange(s)
                return (n//p*(a+t*rng.randrange(count)-2*w))%m,'direct'
            actual=rho(p)
            while F(prefix,1<<bits)<actual<F(prefix+1,1<<bits):
                prefix=2*prefix+rng.getrandbits(1)
                bits+=1
            residual=F(prefix+1,1<<bits)<=actual
            break
    if residual:
        s=(p-1)//2
        j0=rng.randrange((s-1)//t*t,s-1)
        j1=rng.randrange(s//t*t,s)
        return (n//p*(a+t*rng.randrange(count)-2*(j0-j1)))%m,'residual'
    while True:
        if m0>m and rng.randrange(m0)>=m:
            if p is None:
                p=least_factor(n)
            z=rng.randrange(m,m0)
            break
        b=rng.randrange(m)
        if min(b,m-b)>2*n:
            return b,'clear'
        if p is None:
            p=least_factor(n)
        z=(pow(n//p,-1,m)*b)%m
        if z<m0:
            break
    s=(p-1)//2
    lens=(s-1,s)
    complete=[length//t*t for length in lens]
    while True:
        status=[rng.randrange(length)<full for length,full in zip(lens,complete)]
        if any(status):
            break
    pivot=status.index(True)
    other=1-pivot
    left,right=(0,complete[other]) if status[other] else (complete[other],lens[other])
    z_other=rng.randrange(left,right)
    needed=(pow(2,-1,t)*(a-z))%t if t>1 else 0
    z_pivot=((z_other+needed if pivot==0 else z_other-needed)%t
             +t*rng.randrange(complete[pivot]//t))
    w=z_pivot-z_other if pivot==0 else z_other-z_pivot
    admitted=(z+2*w)%m0
    assert 0<=admitted<m and admitted%t==a
    return (n//p*(admitted-2*w))%m,'seam'
