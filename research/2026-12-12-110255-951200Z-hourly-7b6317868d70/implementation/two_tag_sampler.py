"""Two Jacobi-minus tags sharing one hidden quadratic parent.

Dependency imports are documented in README.md. Public routines take no
factors. n must be a product of two distinct odd primes. `sample_pair`
needs the TRUE square-class relation of x; a wrong supplied relation is
executed mechanically but does not have the claimed posterior law.
"""
import argparse
from dataclasses import dataclass, asdict
from fractions import Fraction as F
from math import gcd, isqrt
import json
import random

import fejer_aligned_sampler as fejer
from haar_tilted_quadratics import bandwidth_two_noise


@dataclass(frozen=True)
class PairSample:
    values: tuple[int, ...]
    reports: tuple[int, ...]


@dataclass(frozen=True)
class FreshSample:
    g: int
    x: int
    values: tuple[int, ...]
    reports: tuple[int, ...]


def _input_n(n):
    if not isinstance(n, int) or n < 9 or n % 2 == 0:
        raise ValueError("n must be a product of two distinct odd primes")


def _row_tags(n, tags):
    tags = tuple(tags)
    if any(not isinstance(a, int) or fejer.jacobi(a, n) != -1 for a in tags):
        raise ValueError("every row tag must be a Jacobi-minus unit")
    return tuple(a % n for a in tags)


def _alpha(p, count):
    numerator = (2*p-1)**count
    return F(numerator, numerator+(p-2)*p**count)


def _s_values(n, tags, rng, *, both_coincident=False, stats=None):
    # Reuse the existing ticket-factor cache and its rare zero-ticket path.
    ctx = fejer._Context(n, 1, len(tags), rng, stats)
    types = {}
    rows = []
    for tag in tags:
        zeros = 1
        for p in ctx.ticket():
            if p not in types:
                positive_count = sum(fejer.jacobi(a, p) == 1 for a in tags)
                types[p] = both_coincident or fejer.coin(_alpha(p, positive_count), rng)
            positive = fejer.jacobi(tag, p) == 1
            if not (positive and types[p]) or fejer.coin(F(p,2*p-1),rng):
                zeros *= p
        other = n//zeros
        if other == 1:
            rows.append(0)
        else:
            square = pow(fejer.unit(other,rng),2,other)
            rows.append(zeros*(square*pow(zeros,-1,other)%other))
    return tuple(rows)


def sample_values(n, tags, *, rng=None, stats=None):
    """Exact unconditional S-only marginal for ANY written row-tag list.

    No relation or orientation guesses are used. Tags are all Jacobi-minus;
    parent types are shared across the entire list. Expected work is
    polynomial in its length and log n under the semiprime promise.
    """
    _input_n(n)
    tags = _row_tags(n,tags)
    rng = random.SystemRandom() if rng is None else rng
    return _s_values(n,tags,rng,stats=stats)


def _trial_pair(n):
    p = 3
    while p <= isqrt(n) and n % p:
        p += 2
    if p > isqrt(n):
        raise ValueError("input violates the semiprime promise")
    return p,n//p


def _eta(n,m):
    # Prefer the paper's simple gate at canonical counts. For smaller
    # counts the larger gate preserves exactness but can cost sqrt(n).
    upper = F(2*n*3**m,5**m)
    return F(1,n*n) if upper <= F(1,n*n) else min(F(1),upper)


def _type_weights(p,q,m):
    a,b = _alpha(p,m),_alpha(q,m)
    return (a*b,a*(1-b),(1-a)*b,(1-a)*(1-b))


def _residual_weights(p,q,m,eta):
    weights = list(_type_weights(p,q,m))
    weights[0] -= 1-eta
    if min(weights) < 0:
        raise ArithmeticError("correction envelope does not dominate the formal type law")
    return tuple(w/eta for w in weights)


def _categorical(weights,rng):
    remaining = F(1)
    for index,w in enumerate(weights[:-1]):
        if w and fejer.coin(w/remaining,rng):
            return index
        remaining -= w
    return len(weights)-1


def _known_type_values(p,q,tags,types,rng):
    """Return (S,Y) with supplied factors/types, before reporting noise."""
    parents = (1 if types[0] else rng.randrange(2,p),
               1 if types[1] else rng.randrange(2,q))
    sp,yp,sq,yq = [],[],[],[]
    for prime,u,out_s,out_y in ((p,parents[0],sp,yp),(q,parents[1],sq,yq)):
        inv_u = pow(u,-1,prime)
        for tag in tags:
            positive = fejer.jacobi(tag,prime)==1
            if u==1:
                if positive:
                    s=0 if fejer.coin(F(1,2*prime-1),rng) else pow(rng.randrange(1,prime),2,prime)
                else:
                    s=pow(rng.randrange(prime),2,prime)
                y=s
            else:
                s=pow(rng.randrange(prime),2,prime)
                w=pow(rng.randrange(prime),2,prime) if positive else rng.randrange(prime)
                y=((1-u)*(1-u*u)+((1+u)*s-w)*inv_u)%prime
            out_s.append(s)
            out_y.append(y)
    inverse=pow(p,-1,q)
    ss=tuple(a+p*((b-a)*inverse%q) for a,b in zip(sp,sq))
    yy=tuple(a+p*((b-a)*inverse%q) for a,b in zip(yp,yq))
    return ss,yy


def sample_pair(n,g,x,relation,*,m=None,rng=None,stats=None):
    """Exact paired law when relation is correct: 'square' or 'opposite'.

    Default m=512*ceil(log2(2n)) rows PER PANEL. With smaller explicit m,
    exactness remains valid but the cost is poly(m,log n)+eta*sqrt(n),
    where eta=_eta(n,m). A false relation is allowed to run to completion
    solely for the verified-search construction, with no exact-law claim.
    """
    _input_n(n)
    if not isinstance(g,int) or fejer.jacobi(g,n)!=-1:
        raise ValueError("g must be a Jacobi-minus unit")
    if not isinstance(x,int) or fejer.jacobi(x,n)!=1:
        raise ValueError("x must be a Jacobi-plus unit")
    if relation not in ("square","opposite"):
        raise ValueError("relation must be 'square' or 'opposite'")
    m=512*(2*n-1).bit_length() if m is None else m
    if not isinstance(m,int) or m<1:
        raise ValueError("m must be a positive integer")
    rng=random.SystemRandom() if rng is None else rng
    if relation=="square":
        answer=fejer.sample(n,g,2*m,2,rng=rng,stats=stats)
        return PairSample(answer.values,answer.reports)
    tags=(g%n,)*m+(g*x%n,)*m
    eta=_eta(n,m)
    if fejer.coin(eta,rng):
        if stats is not None:
            stats["opposite_correction_gates"]=stats.get("opposite_correction_gates",0)+1
        p,q=_trial_pair(n)
        index=_categorical(_residual_weights(p,q,m,eta),rng)
        types=((True,True),(True,False),(False,True),(False,False))[index]
        values,ys=_known_type_values(p,q,tags,types,rng)
    else:
        values=_s_values(n,tags,rng,both_coincident=True,stats=stats)
        ys=values
    return PairSample(values,tuple((y+bandwidth_two_noise(n,rng))%n for y in ys))


class FreshTags:
    """Fresh numerical x with one private setup, possibly a trusted promise.

    With a genuine supplied Jacobi-plus nonsquare `pseudosquare`, all calls
    are exact. If omitted, it is drawn once from the Jacobi-plus units;
    the probability of a good setup is 1/2. Only verified-search domination
    is claimed unconditionally in that case. No per-call orientation gamble.
    """
    def __init__(self,n,*,pseudosquare=None,rng=None):
        _input_n(n)
        self.n=n
        self.rng=random.SystemRandom() if rng is None else rng
        if pseudosquare is None:
            while True:
                pseudosquare=fejer.unit(n,self.rng)
                if fejer.jacobi(pseudosquare,n)==1:
                    break
            self.trusted=False
        else:
            if not isinstance(pseudosquare,int) or fejer.jacobi(pseudosquare,n)!=1:
                raise ValueError("pseudosquare must at least be a Jacobi-plus unit")
            self.trusted=True  # The nonsquare condition itself is an input promise.
        self._b=pseudosquare%n

    def draw(self,*,g=None,m=None,stats=None):
        if g is None:
            while True:
                g=fejer.unit(self.n,self.rng)
                if fejer.jacobi(g,self.n)==-1:
                    break
        e=self.rng.randrange(2)
        z=fejer.unit(self.n,self.rng)
        x=pow(self._b,e,self.n)*z*z%self.n
        bank=sample_pair(self.n,g,x,"opposite" if e else "square",m=m,rng=self.rng,stats=stats)
        return FreshSample(g%self.n,x,bank.values,bank.reports)


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("n",type=int)
    parser.add_argument("g",type=int)
    parser.add_argument("x",type=int)
    parser.add_argument("relation",choices=("square","opposite"))
    parser.add_argument("--m",type=int,help="override panel count; small counts lose the polynomial expected bound")
    parser.add_argument("--seed",type=int,help="reproducible test stream, not exact randomness")
    args=parser.parse_args()
    rng=random.Random(args.seed) if args.seed is not None else None
    print(json.dumps(asdict(sample_pair(args.n,args.g,args.x,args.relation,m=args.m,rng=rng)),sort_keys=True))


if __name__=="__main__":
    main()
