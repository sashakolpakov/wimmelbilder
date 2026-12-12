"""Exact phase coins for common integer quantiles; Python 3 with python-flint."""
from math import gcd, isqrt, lcm
from random import SystemRandom
from flint import acb, arb, ctx, fmpz

def root(m, exponent):
    exponent %= m
    if exponent == 0:
        return acb(1)
    return acb(0, 2*arb.pi()*exponent/m).exp()

def series(m, s, length):
    """Sum z^i and i*z^i on the half-open interval 0<=i<length."""
    if length == 0:
        return acb(0), acb(0)
    if s % m == 0:
        return acb(length), acb(length*(length-1)//2)
    z, power = root(m,s), root(m,s*length)
    denom=1-z
    return (1-power)/denom, (z-length*power+(length-1)*power*z)/(denom*denom)

def mean_ball(n,m,a,b,p,bits):
    """Complex enclosure of the physical mean, given its native least prime."""
    q,P=n//p,p-1
    s=a+b
    with ctx.workprec(max(80,bits+8*(n*m).bit_length()+16)):
        def hinge(offset):
            first=max(0,min(P,(-offset)//2+1))
            geometric,linear=series(m,s,P-first)
            return root(m,s*first)*((offset+2*first)*geometric+2*linear)
        def clipped(offset):
            return hinge(offset)-hinge(offset-P+2)
        F=acb(0)
        for d in (-2,-1,0):
            F+=root(m,b*d)*(clipped((d+1)*P)-clipped(d*P))
        F/=P*(P-2)
        jseries,_=series(m,s*P-2*b,q)
        return root(m,(a+3*b)*q)*jseries*F/q

class Ticket:
    def __init__(self,rng):
        self.prefix=0
        self.bits=0
        self.rng=rng
    def extend(self,bits):
        if bits>self.bits:
            extra=bits-self.bits
            self.prefix=(self.prefix<<extra)+self.rng.getrandbits(extra)
            self.bits=bits
    def compare(self,probability):
        while True:
            self.extend(max(8,2*self.bits))
            with ctx.workprec(self.bits+32):
                target=probability(self.bits)
                den=1<<self.bits
                if arb(self.prefix+1)/den <= target:
                    return 1
                if target <= arb(self.prefix)/den:
                    return 0

def least_through(n,limit):
    return next((d for d in range(2,min(limit,isqrt(n))+1) if n%d==0),None)

def transverse_factor(n,m,s,b,inv):
    R=isqrt(n)
    g=gcd(s,m)
    S=m//g
    t=min(s%m,(-s)%m)
    upper=min(R,1+3*m*inv//(2*t))
    reach=m*inv//(2*R)
    j0=-reach+(-2*b+reach)%g
    inverse=pow(s//g,-1,S)
    for j in range(j0,reach+1,g):
        v=(1+inverse*((j+2*b)//g))%S
        for d in range(5+(v-5)%S,upper+1,S):
            if n%d==0:
                return d
    return None

def fresh_site_coin(n,m,a,b,component,rng):
    if fmpz(n).is_prime():
        first=1
    else:
        first=n//(2 if n%2==0 else 3)
    if n>3 and fmpz(n).is_prime():
        u=n
    else:
        u=next(i for i in range(4,10) if 3*n%i==0)
    third=3*n//u
    den=lcm(n-first,n-third)
    rank=rng.randrange(den)
    x1=first+(n-first)*rank//den
    x3=third+(n-third)*rank//den
    ticket=Ticket(rng)
    return ticket.compare(lambda bits:(1+getattr(root(m,a*x1+b*x3),component))/2)

def _sample(n,m,a,b,mode,component,rng):
    if n<2 or m<1 or component not in ('real','imag'):
        raise ValueError('expected n>=2, m>=1 and real or imag')
    if m==1:
        return ('bit',1 if component=='real' else rng.randrange(2))
    if n%2==0 or n%3==0 or fmpz(n).is_prime():
        return ('bit',fresh_site_coin(n,m,a,b,component,rng))
    a,b=a%m,b%m
    s=(a+b)%m
    if mode!='exposed' and (s==0 or m>isqrt(n)):
        raise ValueError('fixed transverse case requires nonzero a+b and m<=isqrt(n)')
    if s==0 and (2*b)%m==0:
        return ('bit',1 if b==0 and component=='real' else rng.randrange(2))
    T=Ticket(rng)
    R=isqrt(n)
    precision=0
    while True:
        T.extend(precision+2)
        mid=1<<(precision+1)
        left,right=T.prefix+1<=mid-2,T.prefix>=mid+2
        if left or right:
            inv=1<<precision
            if mode=='exposed':
                limit=(1+3*m*inv//(2*min(s,m-s))) if s else m*inv//2
                factor=least_through(n,limit)
            else:
                factor=transverse_factor(n,m,s,b,inv)
            if factor is None:
                return ('bit',int(left))
            break
        if (1<<precision)>=R:
            factor=least_through(n,R)
            break
        precision+=1
    if mode=='factor-or-bit':
        return ('factor',factor)
    p=min(factor,n//factor) if mode=='semiprime' else factor
    if mode=='semiprime' and not (fmpz(p).is_prime() and fmpz(n//p).is_prime()):
        raise ValueError('semiprime promise failed on observed split')
    return ('bit',T.compare(lambda bits:(1+getattr(mean_ball(n,m,a,b,p,bits),component))/2))

def fixed_direction(n,m,a,b,component='real',*,semiprime=False,rng=None):
    """Return ('factor',d) or ('bit',value); trusted semiprimes always return a bit."""
    return _sample(n,m,a,b,'semiprime' if semiprime else 'factor-or-bit',component,rng or SystemRandom())

def exposed_direction(n,m,choose_b,component='real',*,rng=None):
    """Expose uniform s, let choose_b(s) set b, then sample the actual phase coin."""
    rng=rng or SystemRandom()
    if m<1:
        raise ValueError('m must be positive')
    s=rng.randrange(m)
    b=choose_b(s)%m
    _,bit=_sample(n,m,s-b,b,'exposed',component,rng)
    return s,b,bit
