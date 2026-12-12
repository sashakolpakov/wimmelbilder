"""Certified real covers for small relative values of sparse Laurent mode sums.

Coordinates are exact ticks of log2(x). A signed term (exponent, coefficient,
n_power) means coefficient * n**n_power * x**exponent. Only logarithms of
the coefficient magnitudes are evaluated. python-flint supplies Arb balls.
"""
from math import isqrt
from random import Random
from fractions import Fraction
from itertools import combinations
import json

from flint import arb, ctx


def merge(boxes):
    out = []
    for a, b in sorted(boxes):
        if a > b:
            continue
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def gaps(lo, hi, boxes):
    for a, b in boxes:
        if lo < a:
            yield lo, a
        lo = max(lo, b)
    if lo < hi:
        yield lo, hi


def lower_integer(x):
    return int(x.lower().floor().unique_fmpz())


def upper_integer(x):
    return int(x.upper().ceil().unique_fmpz())


class Cover:
    def __init__(self, n, terms):
        self.n = n
        self.k = len(terms)
        assert self.k and len({a for a, c, s in terms}) == self.k
        assert all(c and s >= 0 for a, c, s in terms)
        self.scale = 256*self.k*n
        self.places = 10+self.k*(self.scale.bit_length()+5)
        height = max(abs(c).bit_length() + abs(a).bit_length() + s.bit_length()
                     for a, c, s in terms)
        ctx.prec = 256+4*(self.places+self.k*(height+n.bit_length()))
        self.delta = arb(2)**(-self.places)
        self.ln2 = arb(2).log()
        self.log_n = arb(n).log()/self.ln2
        self.log_cache = {}
        self.calls = 0
        self.bisections = 0
        self.terms = tuple(terms)
        self.max_tick = n.bit_length()*self.scale

    def log_coefficient(self, term):
        _, coeff, n_power = term
        if term not in self.log_cache:
            self.log_cache[term] = arb(abs(coeff)).log()/self.ln2 + n_power*self.log_n
        return self.log_cache[term]

    def log_size(self, term, t):
        return self.log_coefficient(term) + term[0]*t

    def scaled_value(self, terms, tick, normal=None):
        t = arb(tick)/self.scale
        logs = [self.log_size(term,t) for term in terms]
        if normal is None:
            normal = max(range(len(logs)), key=lambda j: logs[j].mid())
        ref = logs[normal]
        value = arb(0)
        for (_, coeff, _), z in zip(terms, logs):
            diff = z-ref
            # Independent bound for underflowed terms.
            if diff < -(self.places + self.k.bit_length()+20):
                value += arb(0, self.delta/(1024*self.k))
            else:
                mag = (diff*self.ln2).exp()
                value += mag if coeff > 0 else -mag
        assert value.rad() < self.delta/8
        return value  # normalized by a positive magnitude

    def cover(self, terms, lo, hi):
        self.calls += 1
        if hi-lo <= 2*self.k+4:
            return [(lo,hi)]
        if len(terms) == 1:
            return []
        cross = []
        for ti, tj in combinations(terms,2):
            q = (self.log_coefficient(tj)-self.log_coefficient(ti))*self.scale/(ti[0]-tj[0])
            if q < lo-2 or q > hi+2:
                continue
            a,b = lower_integer(q)-1, upper_integer(q)+1
            assert b-a <= 5
            cross.append((max(lo,a),min(hi,b)))
        cross = merge(cross)
        collected = list(cross)
        for left,right in gaps(lo,hi,cross):
            if right-left <= 2*self.k+4:
                collected.append((left,right))
                continue
            t = arb(left+right)/(2*self.scale)
            sizes = [self.log_size(term,t) for term in terms]
            j = max(range(len(terms)),key=lambda i:sizes[i].mid())
            assert all(i == j or sizes[j]>sizes[i] for i in range(len(terms)))
            exponent = terms[j][0]
            derivative = tuple((a,c*(a-exponent),s) for a,c,s in terms if a != exponent)
            critical = self.cover(derivative,left,right)
            collected += critical
            for a,b in gaps(left,right,critical):
                if b-a <= 2*self.k+4:
                    collected.append((a,b))
                    continue
                deriv = self.scaled_value(derivative,(a+b)//2)
                assert deriv > 0 or deriv < 0
                increasing = deriv > 0
                while b-a > 2*self.k+4:
                    mid = (a+b)//2
                    self.bisections += 1
                    value = self.scaled_value(terms,mid,j)
                    if value > self.delta:
                        positive = True
                    elif value < -self.delta:
                        positive = False
                    else:
                        assert abs(value)<2*self.delta
                        a,b = max(a,mid-self.k-1), min(b,mid+self.k+1)
                        break
                    if positive == increasing:
                        b = mid
                    else:
                        a = mid
                collected.append((a,b))
        return merge(collected)

    def candidates(self):
        boxes = self.cover(self.terms,0,self.max_tick)
        out = set()
        for a,b in boxes:
            left = (self.ln2*a/self.scale).exp()
            right = (self.ln2*b/self.scale).exp()
            out.update(range(max(2,lower_integer(left)), min(self.n-1,upper_integer(right))+1))
        return sorted(out), boxes


def run(name, n, terms, targets, *, brute=False):
    inspector = Cover(n,terms)
    candidates, boxes = inspector.candidates()
    hits = [x for x in candidates if n%x == 0]
    assert set(targets) <= set(hits)
    if brute:
        for x in range(2,n):
            vals = [c*n**s*Fraction(x)**a for a,c,s in terms]
            if abs(sum(vals)) * (1 << inspector.places) <= max(map(abs,vals)):
                assert x in candidates
    return dict(name=name,n=n,terms=terms,targets=targets,returned_divisors=hits,
                candidate_count=len(candidates),real_boxes=len(boxes),calls=inspector.calls,
                bisections=inspector.bisections,guard_bits=inspector.places,brute=brute)


def main():
    e = 1 << 192
    examples = [
        run("exact root at x=y, binary exponent",1009**2,
            [(e,1,0),(-e,-1,e)],[1009]),
        run("known ratio x/y=2, matched constant operand scaling",2*1009**2,
            [(e+1,1,0),(e,-1009,0),(-e-1,1,e+1),(-e,-2018,e)],[1009]),
        run("repeated zero of sparse terms",91,[(2,1,0),(1,-14,0),(0,49,0)],[7],brute=True),
        run("no true integer root",143,[(3,1,0),(-2,-3,2),(0,-1,0)],[],brute=True),
        run("proper cofactor cancellation, signed terms",11*17,
            [(3,1,0),(2,-11,0),(-2,1,2),(-1,-17,1)],[11],brute=True),
        run("positive offset one in raw units on a binary-power root",1009*1013,
            [(e+1,1,0),(e,-1009,0),(-e-1,1,e+1),(-e,-1013,e),(0,1,0)],[1009]),
        run("degree one and empty tropical crossing",77,[(1,1,0)],[],brute=True),
    ]
    for n in (1009*1013,1009*2003):
        # A family determined solely by n. Its band is centered on the Fermat sum.
        nearest = 2*(isqrt(n)+1)
        terms = [(e+1,1,0),(e,-nearest,0),(e-1,n,0),
                 (-e-1,1,e+1),(-e,-nearest,e),(-e+1,n,e-1),(0,1,0)]
        targets = [1009,1013] if n == 1009*1013 else []
        examples.append(run("public nearest even Fermat level",n,terms,targets))
    rng = Random(721916)
    checks = []
    for serial in range(72):
        n = rng.choice([25,35,55,65,77,91,143,169])
        exponents = rng.sample([i for i in range(-7,8) if i],rng.randrange(2,6))
        terms = [(a,rng.choice([-3,-2,-1,1,2,3]),max(0,-a)) for a in exponents]
        targets = []
        if serial % 2 == 0:
            x = next(i for i in range(2,n) if n % i == 0)
            offset = sum(c*n**s * Fraction(x)**a for a,c,s in terms)
            assert offset.denominator == 1
            if offset:
                terms.append((0,-int(offset),0))
            targets = [x]
        checks.append(run("exact-grid control "+str(serial),n,terms,targets,brute=True))
    print(json.dumps(dict(fixtures=examples, exact_grid_controls=checks),
                     indent=2,sort_keys=True))


if __name__=="__main__":
    main()
