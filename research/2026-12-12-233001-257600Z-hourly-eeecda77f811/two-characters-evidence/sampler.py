"""Exact count sampling for Bin(m,p) tilted by |1-exp(2πi(a+yK))|².

All probability and angle inputs are integers or fractions; angles are in turns.
Arb enclosures are used only in lazy real coins. Pass a system RNG for production.
"""
from dataclasses import dataclass
from fractions import Fraction as F

from flint import arb, ctx


class EmptyLaw(ValueError):
    """No positive mass has been admitted."""


def centered(x):
    x = F(x) % 1
    return x - 1 if x > F(1, 2) else x


def rational_coin(probability, rng):
    return rng.randrange(probability.denominator) < probability.numerator


def ball(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def ball_coin(evaluator, rng, stats, guard, logarithmic=False):
    prefix, used, count = 0, 0, 16
    while True:
        prefix = (prefix << (count-used)) + rng.getrandbits(count-used)
        with ctx.workprec(count+guard):
            threshold = evaluator()
            lo = arb(prefix) / (1 << count)
            hi = arb(prefix+1) / (1 << count)
            if logarithmic:
                hi = hi.log()
                if prefix:
                    lo = lo.log()
            stats["largest_tape_bits"] = max(stats["largest_tape_bits"], count)
            if hi <= threshold:
                return True
            if (prefix or not logarithmic) and lo >= threshold:
                return False
        used, count = count, 2*count


def size(x):
    x = F(x)
    return abs(x.numerator).bit_length() + x.denominator.bit_length()


def ceil(x):
    return -((-x.numerator)//x.denominator)


def surrounding_shells(low, high, peak):
    output = [(peak,peak)]
    width = 1
    while peak-width >= low or peak+width <= high:
        if peak-width >= low:
            output.append((max(low,peak-2*width+1), peak-width))
        if peak+width <= high:
            output.append((peak+width,min(high,peak+2*width-1)))
        width *= 2
    return output


def peak(m,p,mu,lo,hi,square):
    while lo<hi:
        k=(lo+hi)//2
        ratio = F(m-k,k+1) * p/(1-p)
        if square:
            ratio *= ((k+1-mu)/(k-mu))**2
        if ratio>=1:
            lo=k+1
        else:
            hi=k
    return lo


def build_shells(m,p,square):
    mu=m*p
    pieces=[(0,m)] if not square else [(0,ceil(mu)-1),(mu.numerator//mu.denominator+1,m)]
    result=[]
    for lo,hi in pieces:
        if lo<=hi:
            result.extend(surrounding_shells(lo,hi,peak(m,p,mu,lo,hi,square)))
    return result


@dataclass(frozen=True)
class Plan:
    m: int
    p: F
    a: F
    y: F
    mu: F
    variance: F
    t: F
    spread: F
    branch: str

    def phase(self,k):
        return centered(self.a + self.y*k)

    def envelope(self,k):
        if self.branch=="narrow":
            return 80*(self.t**2+self.y**2*(k-self.mu)**2)
        return F(4)


def make_plan(m,p,a,y):
    p,a,y=F(p),centered(a),centered(y)
    if m<0 or not 0<=p<=1:
        raise ValueError("m must be nonnegative and p a probability")
    mu=m*p
    variance=m*p*(1-p)
    t=abs(centered(a+y*mu))
    spread=variance*y*y
    if variance==0:
        if t==0:
            raise EmptyLaw("the single supported count has zero intensity")
        branch="point"
    elif y==0:
        if a==0:
            raise EmptyLaw("the intensity vanishes at every count")
        branch="base"
    else:
        branch="narrow" if spread<=1 else "broad"
    return Plan(m,p,a,y,mu,variance,t,spread,branch)


class Sampler:
    def __init__(self,m,p,a,y):
        self.plan=make_plan(m,p,a,y)
        self.shells={}
        self.log_constants={}
        q=self.plan
        self.guard=64+3*(m.bit_length()+size(q.p)+size(q.a)+size(q.y)+size(q.mu))
        if q.branch!="point":
            self.shells[False]=build_shells(m,q.p,False)
        if q.branch=="narrow":
            self.shells[True]=build_shells(m,q.p,True)

    def proposed_count(self,square,rng,stats):
        q=self.plan
        shells=self.shells[square]
        while True:
            stats["shell_proposals"]+=1
            lo,hi=rng.choice(shells)
            k=rng.randrange(lo,hi+1)
            factor=F(hi-lo+1)
            if square:
                factor*=((k-q.mu)**2)/q.variance
            def weight():
                prec=ctx.prec
                if prec not in self.log_constants:
                    self.log_constants[prec]=(arb(q.m+1).lgamma(),ball(q.p).log(),ball(1-q.p).log())
                coef,lp,lq=self.log_constants[prec]
                return (coef-arb(k+1).lgamma()-arb(q.m-k+1).lgamma()
                        +k*lp+(q.m-k)*lq+ball(factor).log())
            if ball_coin(weight,rng,stats,self.guard,True):
                return k

    def draw(self,rng,stats):
        q=self.plan
        if q.branch=="point":
            return int(q.mu)
        if q.branch=="base":
            return self.proposed_count(False,rng,stats)
        while True:
            stats["outer_proposals"]+=1
            square=False
            if q.branch=="narrow":
                square=rational_coin(q.spread/(q.t*q.t+q.spread),rng)
                stats["square_component"]+=int(square)
            k=self.proposed_count(square,rng,stats)
            phase=q.phase(k)
            if phase==0:
                stats["zero_phases"]+=1
                continue
            envelope=q.envelope(k)
            def accept():
                return 4*ball(phase).sin_pi()**2/ball(envelope)
            if ball_coin(accept,rng,stats,self.guard):
                return k
