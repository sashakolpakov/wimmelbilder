"""Registered exact forward controls. Known factors occur only in this grader."""
from collections import Counter
from fractions import Fraction
from math import gcd, lcm
from random import Random
import json

from broad_sampler import sample, exact_cdf, decode_first, decode_rectangle


def least(n):
    return next(d for d in range(2, n + 1) if n % d == 0)


def rat(x):
    return [x.numerator, x.denominator]


def physical(n, C, p):
    M, Q = n * C, n * C // p
    a, b = M - Q, M - 3 * Q
    period = lcm(a, b)
    for r in range(period):
        yield Q + a * r // period, 3 * Q + b * r // period


def assert_ticket(diag, label, cdf):
    den = 1 << diag['ticket_bits']
    lo = Fraction(diag['ticket_prefix'], den)
    hi = Fraction(diag['ticket_prefix'] + 1, den)
    assert cdf[label] <= lo and hi <= cdf[label + 1]


class ForcedPrefix(Random):
    def __init__(self, boundary, seed):
        super().__init__(seed)
        self.boundary = boundary
    def getrandbits(self, bits):
        if self.boundary is not None:
            c, self.boundary = self.boundary, None
            return c.numerator * (1 << bits) // c.denominator
        return super().getrandbits(bits)


def run():
    totals = Counter()
    profile_results = []
    fixtures = [(n, n) for n in (25, 35, 49, 55, 77)]
    fixtures += [(n, C) for n in (25, 35) for C in (1, n*n)]
    branches = Counter()
    for n, C in fixtures:
        p, M = least(n), n*C
        s, q = (p-1)//2, n//p
        cuts = (0, M//3, 2*M//3, M)
        rows = [(1, 0), (2, -1), (-1, 3), (n+2, 2*n+1)]
        counts = [Counter() for _ in rows]
        vw = Counter()
        vcounts = Counter()
        atoms = 0
        for x, y in physical(n, C, p):
            atoms += 1
            A, B = (3*x-y) % M, (n*(x-y)) % M
            assert B % n == 0
            v = B//n
            w = x + s*(y-x) - M
            vw[v,w] += 1
            vcounts[v] += 1
            for a, (k, ell) in enumerate(rows):
                h = (k*A+ell*B) % M
                label = next(j for j in range(3) if cuts[j] <= h < cuts[j+1])
                counts[a][v,label] += 1
        totals['physical_atoms'] += atoms
        assert len(vcounts) == C and len(set(vcounts.values())) == 1
        for v in range(C):
            for w in range(1-s, s-1):
                mult = sum(i-j == w for i in range(s-1) for j in range(s))
                assert vw[v,w] == 2*q*mult
                totals['vw_fibers'] += 1
            for a, (k, ell) in enumerate(rows):
                cdf = exact_cdf(n, C, k, ell, v, cuts, p)
                direct = [Fraction(sum(counts[a][v,j] for j in range(t)), vcounts[v])
                          for t in range(4)]
                assert cdf == direct
                assert all(abs(c-Fraction(t,M)) <= Fraction(1,q)
                           for c,t in zip(cdf,cuts))
                totals['conditional_cdf_profiles'] += 1
        for a, (k,ell) in enumerate(rows):
            for seed in range(12):
                diag = {}
                preset = None if seed % 2 else (7*seed+1) % C
                v,label = sample(n, cuts, k, ell, C, preset, Random(seed+100*a), diag)
                assert_ticket(diag,label,exact_cdf(n,C,k,ell,v,cuts,p))
                branches[diag['branch']] += 1
                totals['seeded_calls'] += 1
                totals['trial_divisions'] += diag.get('trial_divisions',0)
            for t in cuts[1:-1]:
                diag = {}
                v,label = sample(n,cuts,k,ell,C,0,ForcedPrefix(Fraction(t,M),a),diag)
                assert diag['branch'] == 'repair'
                assert_ticket(diag,label,exact_cdf(n,C,k,ell,v,cuts,p))
                totals['forced_repair_calls'] += 1
        profile_results.append(dict(n=n,C=C,atoms=atoms,profiles=4*C))
    assert branches['fast'] and branches['repair']

    invalid = [dict(n=15,cuts=(0,225)), dict(n=35,cuts=(0,1225),k=5),
               dict(n=35,cuts=(0,1225),v=35),dict(n=35,cuts=(0,10,10,1225))]
    for kwargs in invalid:
        try:
            sample(**kwargs)
            raise AssertionError('invalid input accepted')
        except ValueError:
            totals['invalid_rejections'] += 1

    p = 664613997892457936451903530140184963
    q = 996920996838686904677855295210326351
    n,C = p*q,p*q
    M,v = n*C,n//4
    cuts = (0,(M+1)//2,M)
    theta = Fraction(q+1,2*q)
    large = []
    for seed in range(32):
        diag = {}
        got_v,label = sample(n,cuts,C=C,v=v,rng=Random(239000+seed),diagnostic=diag)
        assert got_v == v and diag['branch'] == 'fast'
        assert_ticket(diag,label,[Fraction(0),theta,Fraction(1)])
        large.append(dict(seed=239000+seed,label=label,**diag))
    # Safe-v extremes for every W follow from integer endpoint inequalities;
    # this also checks the actual rounding at the integer half cut.
    s = (p-1)//2
    assert 0 < p*v+2*(1-s)
    assert 2*(p*v+2*(s-2)) < p*C
    assert 0 < v <= (C-3)//2

    scalar = []
    for native in (25,35,49,55,77,125,143,175,221,245,323,343,385):
        p = least(native)
        for power in (1,8):
            N = native**power
            first = Fraction(1,2)-Fraction(2,N)-Fraction(2,N*(p-1))
            second = Fraction(N-3,4*N)*(1+Fraction(p,N))
            if power == 1:
                pairs = [(Fraction(z,4*N*N),Fraction(z,8*N*N)) for z in (-1,0,1)]
                # Also test the manuscript's larger direct rectangle tolerance.
                pairs += [(Fraction(0),Fraction(z,16*N)) for z in (-1,1)]
            else:
                pairs = [(Fraction(z,2*native**10),)*2 for z in (-2,-1,0,1,2)]
            for e1,e2 in pairs:
                a,b = first+e1,second+e2
                assert decode_first(N,a) == p
                assert decode_rectangle(N,b) == p
                scalar.append(dict(native=native,power=power,p=p,mean1=rat(a),mean2=rat(b),
                                   error1=rat(e1),error2=rat(e2)))
    return dict(scope='Exact finite forward controls; fine scalar means are grading inputs.',
                totals=dict(totals),branches=dict(branches),profiles=profile_results,
                large=dict(n=n,n_bits=n.bit_length(),C=C,v=v,theta=rat(theta),calls=large),
                scalar_reductions=scalar)


if __name__ == '__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
