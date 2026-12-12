"""Exact joint bin labels at the zero residue for supplied common aliases."""
from bisect import bisect_right
from fractions import Fraction as F
from math import gcd, isqrt, lcm
from random import SystemRandom


def ceiling(value):
    return -((-value.numerator)//value.denominator)


class Ticket:
    """A single lazy U[0,1) ticket. An injected RNG is used in reproducible tests."""

    def __init__(self, rng=None, bits=64):
        self.rng = SystemRandom() if rng is None else rng
        self.scale = 1 << bits
        self.k = self.rng.getrandbits(bits)

    def bounds(self):
        return F(self.k, self.scale), F(self.k+1, self.scale)

    def refine(self):
        self.k = 2*self.k+self.rng.getrandbits(1)
        self.scale *= 2

    def at_least(self, boundary):
        while self.k*boundary.denominator < self.scale*boundary.numerator < (self.k+1)*boundary.denominator:
            self.refine()
        return self.k*boundary.denominator >= self.scale*boundary.numerator


def compile_cells(n, C, rows):
    """rows contain (signed multiplier a, denominator t, alias z, sorted cuts including 0)."""
    if n < 25 or gcd(n, 6) != 1 or C <= n or gcd(C, n) != 1:
        raise ValueError("requires an admissible native input and preserving prime pad")
    shifts = []
    T = 1
    for a, t, z, cuts in rows:
        if t < 1 or gcd(C,t) != 1 or (C*z-2*a*t) % n:
            raise ValueError("invalid supplied alias")
        if not cuts or cuts[0] != 0 or list(cuts) != sorted(set(cuts)) or cuts[-1] >= 1:
            raise ValueError("supply canonical half-open cuts starting at zero")
        b = (-2*a*pow(n,-1,C)) % C
        gamma, rem = divmod(t*b-(C*z-2*a*t)//n, C)
        assert rem == 0
        shifts.append((gamma,t,F(C*z-2*a*t,C*t),tuple(cuts)))
        T = lcm(T,t)
    cells = []
    for r in range(T):
        maps = [(F(gamma*r,t),slope,cuts) for gamma,t,slope,cuts in shifts]
        breaks = {F(-1,2),F(0),F(1,2)}
        for shift, slope, cuts in maps:
            if not slope:
                continue
            lower, upper = sorted((shift-slope/2,shift+slope/2))
            for cut in cuts:
                for k in range(ceiling(lower-cut), int((upper-cut)//1)+1):
                    breaks.add((cut+k-shift)/slope)
        ordered = sorted(breaks)
        def label_at(w):
            return tuple(bisect_right(cuts,(shift+slope*w)%1)-1 for shift,slope,cuts in maps)
        for j,left in enumerate(ordered):
            cells.append((r,left,left,label_at(left),F(0)))
            if j+1 < len(ordered):
                right = ordered[j+1]
                # The f(w)=2-4|w| density is affine on each interval.
                mass=(right-left)*(4-4*abs(left)-4*abs(right))/(2*T)
                cells.append((r,left,right,label_at((left+right)/2),mass))
    return T,cells


def cumulative(masses):
    total=F(0)
    cuts=[]
    for mass in masses:
        total+=mass
        cuts.append(total)
    if total != 1:
        raise ArithmeticError("incorrect total mass")
    return cuts


def choose(cdfs,ticket):
    lo,hi=0,len(cdfs)-1
    while lo<hi:
        mid=(lo+hi)//2
        if ticket.at_least(cdfs[mid]):
            lo=mid+1
        else:
            hi=mid
    return lo


def native_masses(n,p,T,cells):
    s=(p-1)//2
    q=n//p
    g=gcd(q,T)
    mod=T//g
    inv=pow(q//g,-1,mod) if mod>1 else 0
    result=[]
    for r,left,right,_,_ in cells:
        if r%g:
            result.append(F(0))
            continue
        u=(r//g*inv)%mod
        if left==right:
            point=p*left
            low,high=ceiling(point),int(point//1)
        else:
            low,high=int((p*left)//1)+1,ceiling(p*right)-1
        low=max(low,1-s)
        high=min(high,s-2)
        first=low+(u-low)%mod
        if first>high:
            result.append(F(0))
            continue
        number=(high-first)//mod+1
        sum_w=number*(2*first+(number-1)*mod)//2
        weight=number*s+sum_w if high<0 else number*(s-1)-sum_w
        result.append(F(weight,s*(s-1)))
    return result


def sample(n,C,rows,ticket=None):
    T,cells=compile_cells(n,C,rows)
    ticket=Ticket(bits=2*n.bit_length()+20) if ticket is None else ticket
    ref=cumulative(c[-1] for c in cells)
    # Zero-mass reference singletons remain represented in the true CDF.
    cuts=sorted(set(ref[:-1]))
    stop=isqrt(n)
    old,H=0,1
    stats=dict(stages=0,divisions=0,categories=len(cells),T=T)
    while True:
        stats['stages']+=1
        for candidate in range(max(2,old+1),min(H,stop)+1):
            stats['divisions']+=1
            if n%candidate==0:
                true=cumulative(native_masses(n,candidate,T,cells))
                return cells[choose(true,ticket)][3],dict(stats,branch='native',height=H)
        if H>=stop:
            raise ValueError("native input must be composite")
        lo,hi=ticket.bounds()
        # The probability of an undecided initial ticket enclosure is O(K/H)
        # even for a narrow caller-supplied starting precision.
        while hi-lo>F(1,H):
            ticket.refine()
            lo,hi=ticket.bounds()
        radius=F(128*(T+1),H)
        j=bisect_right(cuts,hi+radius)-1
        if j<0 or cuts[j]<lo-radius:
            return cells[choose(ref,ticket)][3],dict(stats,branch='public',height=H)
        old,H=H,2*H
