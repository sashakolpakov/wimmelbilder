"""Registered exact finite controls. Native factors below enter only the grade."""
from fractions import Fraction
from itertools import product
from math import gcd
from random import Random
from hashlib import sha256
import json
from flint import arb, ctx, fmpq
from gauss_sampler import ceil_quarter_root, character, harmonic_mean, sample, zero_probability


def ball(x):
    frac = Fraction(x)
    return arb(fmpq(frac.numerator, frac.denominator))


def exhaustive():
    fixtures = {9:3,15:3,35:5,49:7,77:7,143:11,187:11,
                243:3,575:5,899:29,64829:241}
    out = dict(cases=0, genuine_positive_modes=0, padded_overshoot_modes=0,
               exact_periods=0, sparse_gate_cases=0, raw_mass_checks=0)
    with ctx.workprec(190):
        for n,p in fixtures.items():
            L = (2*n-1).bit_length()
            R = ceil_quarter_root(n)
            for length,step,start in product(sorted({1,2,p-1,p,p+1,2*p+3,64*R*L+p//2}),
                                             (1,-2,3), (0,-7)):
                if gcd(step,n)!=1:
                    continue
                u = length % p
                scores = [character(start+step*j,p) for j in range(p)]
                target = sum(scores[:u])
                z = Fraction((length//p) * scores.count(0) + scores[:u].count(0),length)
                assert z == zero_probability(p,start,step,length)
                bands = ((p-1)//2).bit_length()
                total = arb(0)
                gate = min(Fraction(1), Fraction(2*R*L,length))
                for h in range(1,1<<bands):
                    term = harmonic_mean(p,start,step,length,h)
                    total += term
                    if h <= (p-1)//2:
                        out['genuine_positive_modes'] += 1
                        # The analytic bound may be an equality; allow roundoff at 190 bits.
                        assert abs(term) <= arb(p).sqrt()/(length*h)+arb(2)**-120
                    else:
                        out['padded_overshoot_modes'] += 1
                        assert term.is_zero()
                    if gate<1:
                        weight = Fraction(1,bands * (1<<(h.bit_length()-1)))
                        den = gate*(1-z)*weight
                        assert abs(term)<=ball(den)+arb(2)**-120
                assert (total*length).contains(target)
                assert (total*length).rad() < arb(2)**-90
                for s in [-1,1]:
                    prediction = (1-ball(z)+s*total)/2
                    actual = Fraction((length//p)*scores.count(s)+scores[:u].count(s),length)
                    assert (prediction-ball(actual)).contains(0)
                    out['raw_mass_checks']+=1
                out['cases']+=1
                out['exact_periods']+=int(u==0)
                out['sparse_gate_cases']+=int(gate<1)
    return out


def audit(p,start,step,length,h,scale,prefix,bits,result):
    with ctx.workprec(300+bits+2*p.bit_length()):
        mass = (1+harmonic_mean(p,start,step,length,h)*ball(scale))/2
        lo = ball(Fraction(prefix,1<<bits))
        hi = ball(Fraction(prefix+1,1<<bits))
        assert (hi<=mass if result==1 else mass<=lo)


def small_draws(rng):
    stats, outputs = {}, []
    for raw,length in product([False,True],[1,2,31,2049]):
        for _ in range(64):
            value=sample(899,-7,-2,length,raw=raw,rng=rng,stats=stats,audit=audit)
            outputs.append(value+1)
    return {'calls':len(outputs),'digest':sha256(bytes(outputs)).hexdigest(),'counters':stats}


def large_draws(rng):
    n=662567649291894123593736562778652219327064249535459777947332706732860013
    stats = {}
    def forbid(_):
        raise AssertionError("Large complete factoring callback requested")
    values=[sample(n,-7,-2,2**100+3,rng=rng,factor=forbid,stats=stats) for _ in range(32)]
    return {'calls':len(values),'n_bits':n.bit_length(),'whole_factor_requests':0,
            'digest':sha256(bytes(v+1 for v in values)).hexdigest(),'counters':stats}


def guards():
    for n,step,length in [(35,5,11),(35,35,11),(35,1,0),(13,1,5),(26,1,5)]:
        try:
            sample(n,1,step,length)
        except ValueError:
            continue
        raise AssertionError('Expected a guard')
    return 5


rng=Random(202612121907)
print(json.dumps({'field':exhaustive(),'small':small_draws(rng),
                  'large':large_draws(rng),'guards':guards()},indent=2,sort_keys=True))
