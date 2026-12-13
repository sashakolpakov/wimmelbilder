#!/usr/bin/env python3
"""Preregistered exact grades; reference factors never enter sample()."""
from fractions import Fraction as F
from hashlib import sha256
from math import gcd
from random import Random
import json
from sampler import Interval, PublicProfile, FactoredTerminal, sample, intersection_count


def frac(x):
    return [x.numerator, x.denominator]


def main():
    rng = Random(202612130917)
    intersection_checks = 0
    for n in [15, 35, 77, 143]:
        units = [v for v in range(1, n) if gcd(v, n) == 1]
        for _ in range(80):
            I = Interval(n, rng.randrange(n), rng.choice(units), rng.randrange(1, n))
            J = Interval(n, rng.randrange(n), rng.choice(units), rng.randrange(1, n))
            assert intersection_count(I, J) == sum(I.has(x) and J.has(x) for x in range(n))
            intersection_checks += 1
    specifications = [
        (5,7,(0,1,2),(1,1,2)), (5,7,(0,1,3),(1,2,4)),
        (5,7,(2,3,17),(5,2,14)), (5,7,(0,1,1),(1,1,1)),
        (7,11,(3,2,7),(3,2,7)), (7,11,(0,1,3),(1,1,5)),
        (7,11,(0,1,5),(2,2,4)), (7,11,(0,1,38),(17,3,31)),
        (67,71,(0,1,2),(1,1,2)), (67,71,(0,1,5),(2,2,4)),
        (257,263,(0,1,2),(1,1,2)), (257,263,(5,3,7),(8,3,5)),
    ]
    cases, transcript, cache = [], [], {}
    totals = dict(native_sites=0, cutoff_sites=0, lower_mass_checks=0, draws=0,
                  clear=0, direct=0, residual=0, zero=0)
    for index, (p,q,ii,jj) in enumerate(specifications):
        n = p*q
        I,J = Interval(n,*ii),Interval(n,*jj)
        profile = PublicProfile(n,I,J)
        reference = FactoredTerminal(profile,(p,q))
        assert profile.btotal == sum(profile.b_num(x)**2 for x in range(n))
        assert reference.total > 0
        # Independent direct row averages, represented by integer numerators.
        sets = [[x for x in range(n) if interval.has(x)] for interval in [I,J]]
        rows = []
        for interval, physical in zip([I,J],sets):
            cp = [sum(x%p==a for x in physical) for a in range(p)]
            cq = [sum(x%q==a for x in physical) for a in range(q)]
            rows.append([n*int(interval.has(x))-p*cp[x%p]-q*cq[x%q]+interval.length for x in range(n)])
        assert reference.weights == [(a*b)**2 for a,b in zip(*rows)]
        totals['native_sites'] += n
        last = None
        cuts = []
        R = 2
        while R < p:
            den = R*R*(R+2*profile.k0)**2*profile.btotal
            lsum = 0
            for x in range(n):
                sn,tn = I.s_num(x),J.s_num(x)
                bn = sn*tn
                an = rows[0][x]*rows[1][x]
                assert abs(an-bn)*R*R <= 2*R*n*(abs(sn)+abs(tn))+4*n*n
                d = max(0,R*R*abs(bn)-2*R*n*(abs(sn)+abs(tn))-4*n*n)
                num = d*d
                assert num*reference.total <= reference.weights[x]*den
                assert num*profile.btotal <= bn*bn*den
                if d:
                    assert (an > 0)-(an < 0) == (bn > 0)-(bn < 0)
                if last is not None:
                    oldnum,oldden = last[x]
                    assert oldnum*den <= num*oldden
                lsum += num
                totals['cutoff_sites'] += 1
            assert reference.total*R*R <= profile.btotal*(R+2*profile.k0)**2
            rho = 1-F(lsum,den)
            assert 0 <= rho <= min(1,F(28,R)/profile.c)
            cuts.append({'R':R,'rho':frac(rho)})
            last = [profile.lower_parts(x,R) for x in range(n)]
            totals['lower_mass_checks'] += 1
            R *= 2
        draws = 128 if p >= 67 else 16
        count = {b:0 for b in ['clear','direct','residual','zero']}
        max_trial=max_q=max_residual=max_bits=0
        for _ in range(draws):
            out = sample(n,I,J,rng,cache)
            count[out['branch']] += 1
            totals[out['branch']] += 1
            totals['draws'] += 1
            assert out['x'] is not None and reference.weights[out['x']] > 0
            assert out['sign'] == reference.signs[out['x']]
            max_trial=max(max_trial,out['trial']);max_q=max(max_q,out['q_attempts'])
            max_residual=max(max_residual,out['residual_attempts']);max_bits=max(max_bits,out['ticket_bits'])
            transcript.append([index,out])
        cases.append({'n':n,'reference_p':p,'reference_q':q,'I':ii,'J':jj,
                      'overlap':profile.overlap,'W':frac(profile.W),'c':frac(profile.c),
                      'k0':profile.k0,'cuts':cuts,'draws':count,'max_trial':max_trial,
                      'max_public_rejection':max_q,'max_residual_rejection':max_residual,
                      'max_ticket_bits':max_bits})
    crossover=[]
    for n in [35,77,4757,67591]:
        for h in [1,2,3,n//2]:
            a=PublicProfile(n,Interval(n,0,1,h),Interval(n,1,1,h))
            if h==1:
                assert a.c == F(2*n-3,n*n*(n-1))
            else:
                assert a.c >= F(1,16)
            crossover.append({'n':n,'H':h,'c':frac(a.c)})
    print(json.dumps({'protocol':'registered overlapping projected products',
                      'intersection_checks':intersection_checks,'totals':totals,
                      'cases':cases,'crossover':crossover,
                      'draw_digest':sha256(json.dumps(transcript,sort_keys=True).encode()).hexdigest(),
                      'limitations':['Known-factor executable terminal enumerates the finite circle.',
                                     'Native references grade the exact law; none enter the sampler interface.',
                                     'No acquisition guarantee is asserted for disjoint singleton conditioning.']},
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
